# Compiler from DAVE-ML (AIAA S-119) XML to Julia.
#
#   @daveml name "path/to/model.dml"
#
# defines `name(in::NamedTuple = (;))`. Inputs and outputs are NamedTuples keyed by the S-119 `name`,
# in the units the file uses. An input left out takes the file's initialValue, and one with no
# initialValue must be given. The body is straight-line code with the tables held as constants.
using EzXML
export @daveml, daveml_expr, daveml_inputs, daveml_outputs

"Names of the inputs of a compiled model."
function daveml_inputs end
"Names of the outputs of a compiled model."
function daveml_outputs end

# ---- run time helpers ----

@inline _dml_known(::NamedTuple{K}, names) where {K} = all(k -> k in names, K)

@noinline _dml_unknown(model, keys, names) =
    throw(ArgumentError("$model: unknown input in $keys; inputs are $names"))
@noinline _dml_missing(model, name) = throw(ArgumentError("$model: input $name has no initialValue"))

# Index of the lower breakpoint and the fraction toward the next one. `lo` and `hi` say whether the
# file allows extrapolation below and above the table.
@inline function _dml_bracket(bp, x, lo::Bool, hi::Bool)
    n = length(bp)
    n == 1 && return (1, 0.0)
    i = clamp(searchsortedlast(bp, x), 1, n - 1)
    @inbounds f = (x - bp[i]) / (bp[i+1] - bp[i])
    f < 0 && !lo && (f = 0.0)
    f > 1 && !hi && (f = 1.0)
    (i, f)
end

# Multilinear interpolation. `k` is the linear index of the lower corner, `s` the strides.
@inline _dml_interp(d, k, ::Tuple{}, ::Tuple{}) = @inbounds d[k]
@inline function _dml_interp(d, k, f::Tuple, s::Tuple)
    w = f[1]
    a = w == 1 ? 0.0 : _dml_interp(d, k, Base.tail(f), Base.tail(s))
    b = w == 0 ? 0.0 : _dml_interp(d, k + s[1], Base.tail(f), Base.tail(s))
    (1 - w) * a + w * b
end

# ---- XML ----

_kids(n, tag) = [c for c in eachelement(n) if nodename(c) == tag]
function _kid(n, tag)
    for c in eachelement(n)
        nodename(c) == tag && return c
    end
    nothing
end
_attr(n, a, default = nothing) = haskey(n, a) ? n[a] : default
_nums(s) = parse.(Float64, split(s, r"[,\s]+"; keepempty = false))

struct _DmlVar
    id::String
    name::String
    init::Union{Nothing,Float64}
    lo::Float64
    hi::Float64
    math::Union{Nothing,EzXML.Node}
    isinput::Bool
    isoutput::Bool
end

_local(id) = Symbol("v_", id)

# ---- MathML ----

function _math_refs!(refs, n)
    nodename(n) == "ci" && push!(refs, String(strip(nodecontent(n))))
    for c in eachelement(n)
        _math_refs!(refs, c)
    end
    refs
end

function _mathml(n)
    tag = nodename(n)
    if tag == "ci"
        return _local(strip(nodecontent(n)))
    elseif tag == "cn"
        _attr(n, "type", "real") in ("real", "integer") || error("unsupported cn type $(n["type"])")
        return parse(Float64, strip(nodecontent(n)))
    elseif tag == "piecewise"
        out = NaN
        other = _kid(n, "otherwise")
        other === nothing || (out = _mathml(first(eachelement(other))))
        for p in reverse(_kids(n, "piece"))
            val, cond = collect(eachelement(p))
            out = Expr(:if, _mathml(cond), _mathml(val), out)
        end
        return out
    elseif tag == "apply"
        kids = collect(eachelement(n))
        op = nodename(kids[1])
        # NASA's files wrap piecewise in an apply
        op == "piecewise" && length(kids) == 1 && return _mathml(kids[1])
        a = Any[_mathml(k) for k in kids[2:end]]
        if op == "plus"
            return length(a) == 1 ? a[1] : Expr(:call, :+, a...)
        elseif op == "times"
            return length(a) == 1 ? a[1] : Expr(:call, :*, a...)
        elseif op == "minus"
            return Expr(:call, :-, a...)
        elseif op in ("divide", "gt", "lt")
            length(a) == 2 || error("$op takes two arguments")
            return Expr(:call, op == "divide" ? :/ : op == "gt" ? :> : :<, a...)
        elseif op == "power"
            e = a[2]
            e isa Float64 && isinteger(e) && (e = Int(e))
            return Expr(:call, :^, a[1], e)
        elseif op in ("abs", "cos")
            return Expr(:call, Symbol(op), a[1])
        elseif op == "csymbol"
            url = _attr(kids[1], "definitionURL", "")
            endswith(url, "#atan2") || error("unsupported csymbol $url")
            return Expr(:call, :atan, a[1], a[2])      # atan2(y, x)
        end
        error("unsupported MathML operator $op")
    end
    error("unsupported MathML element $tag")
end

# ---- tables ----

# A function element reduced to: dependent variable, independent variables, breakpoints and data.
function _dml_function(fn, bps, tables)
    dep = _kid(fn, "dependentVarRef")
    if dep === nothing
        # simple form: independentVarPts and dependentVarPts
        iv = _kids(fn, "independentVarPts")
        length(iv) == 1 || error("function $(_attr(fn, "name", "?")): only 1D point lists are supported")
        dp = _kid(fn, "dependentVarPts")
        points = _nums(nodecontent(iv[1])); data = _nums(nodecontent(dp))
        length(points) == length(data) || error("function $(_attr(fn, "name", "?")): point lists differ in length")
        return (dep = dp["varID"], ivs = [(iv[1]["varID"], iv[1])], bps = [points], data = data)
    end
    ivs = [(r["varID"], r) for r in _kids(fn, "independentVarRef")]
    defn = _kid(fn, "functionDefn")
    ref = _kid(defn, "griddedTableRef")
    table = ref === nothing ? _kid(defn, "griddedTableDef") : tables[ref["gtID"]]
    table === nothing && error("function $(_attr(fn, "name", "?")): only gridded tables are supported")
    bpv = [bps[r["bpID"]] for r in _kids(_kid(table, "breakpointRefs"), "bpRef")]
    data = _nums(nodecontent(_kid(table, "dataTable")))
    length(bpv) == length(ivs) || error("table and function disagree on dimension")
    length(data) == prod(length, bpv) || error("table size does not match its breakpoints")
    (dep = dep["varID"], ivs = ivs, bps = bpv, data = data)
end

# Statements that look up one function and assign its dependent variable.
function _lookup!(body, f)
    n = length(f.ivs)
    stride = ones(Int, n)
    for d in n-1:-1:1                                   # last breakpoint set changes fastest
        stride[d] = stride[d+1] * length(f.bps[d+1])
    end
    base = Any[1]
    fracs = Symbol[]
    for d in 1:n
        id, node = f.ivs[d]
        i = Symbol("i_", f.dep, "_", d); w = Symbol("f_", f.dep, "_", d)
        x = _local(id)
        haskey(node, "min") && (x = :(max($x, $(parse(Float64, node["min"])))))
        haskey(node, "max") && (x = :(min($x, $(parse(Float64, node["max"])))))
        ex = _attr(node, "extrapolate", "neither")
        ex in ("neither", "min", "max", "both") || error("unknown extrapolate=$ex")
        lo = ex in ("min", "both"); hi = ex in ("max", "both")
        push!(body, :(($i, $w) = _dml_bracket($(f.bps[d]), $x, $lo, $hi)))
        mode = _attr(node, "interpolate", "linear")
        if mode == "floor"
            push!(body, :($w = $w >= 1 ? 1.0 : 0.0))
        elseif mode == "ceiling"
            push!(body, :($w = $w > 0 ? 1.0 : 0.0))
        elseif mode == "discrete"
            push!(body, :($w = $w >= 0.5 ? 1.0 : 0.0))
        elseif mode != "linear"
            error("unsupported interpolate=$mode")
        end
        push!(base, :(($i - 1) * $(stride[d])))
        push!(fracs, w)
    end
    k = Expr(:call, :+, base...)
    push!(body, :($(_local(f.dep)) = _dml_interp($(f.data), $k, ($(fracs...),), ($(stride...),))))
end

# ---- compiler ----

"Julia expression defining function `name` from the DAVE-ML file at `path`."
function daveml_expr(name::Symbol, path::AbstractString)
    doc = EzXML.root(EzXML.readxml(path))

    bps = Dict{String,Vector{Float64}}()
    for b in _kids(doc, "breakpointDef")
        bps[b["bpID"]] = _nums(nodecontent(_kid(b, "bpVals")))
    end
    tables = Dict{String,EzXML.Node}()
    for t in _kids(doc, "griddedTableDef")
        tables[t["gtID"]] = t
    end
    for fn in _kids(doc, "function")                     # tables defined inside a function
        defn = _kid(fn, "functionDefn")
        defn === nothing && continue
        for t in _kids(defn, "griddedTableDef")
            haskey(t, "gtID") && (tables[t["gtID"]] = t)
        end
    end
    funcs = Dict{String,Any}()
    for fn in _kids(doc, "function")
        f = _dml_function(fn, bps, tables)
        funcs[f.dep] = f
    end

    vars = _DmlVar[]
    byid = Dict{String,Int}()
    for v in _kids(doc, "variableDef")
        id = v["varID"]
        calc = _kid(v, "calculation")
        math = calc === nothing ? nothing : first(eachelement(_kid(calc, "math")))
        init = haskey(v, "initialValue") ? parse(Float64, strip(v["initialValue"])) : nothing
        isinput = _kid(v, "isInput") !== nothing ||
                  (math === nothing && init === nothing && !haskey(funcs, id))
        push!(vars, _DmlVar(id, v["name"], init, parse(Float64, _attr(v, "minValue", "-Inf")),
                            parse(Float64, _attr(v, "maxValue", "Inf")), math, isinput,
                            _kid(v, "isOutput") !== nothing))
        byid[id] = length(vars)
    end

    inputs = filter(v -> v.isinput, vars)
    outputs = filter(v -> v.isoutput, vars)
    innames = Tuple(Symbol(v.name) for v in inputs)
    outnames = Tuple(Symbol(v.name) for v in outputs)
    allunique(innames) || error("$path: two inputs share a name")
    allunique(outnames) || error("$path: two outputs share a name")
    isempty(outputs) && error("$path: no variable is marked isOutput")

    body = Any[]
    push!(body, :(_dml_known(in, $innames) || _dml_unknown($(QuoteNode(name)), keys(in), $innames)))

    function clip!(v)
        x = _local(v.id)
        v.lo > -Inf && push!(body, :($x = max($x, $(v.lo))))
        v.hi < Inf && push!(body, :($x = min($x, $(v.hi))))
    end

    for v in inputs
        key = QuoteNode(Symbol(v.name))
        if v.init === nothing
            push!(body, :(haskey(in, $key) || _dml_missing($(QuoteNode(name)), $key)))
            push!(body, :($(_local(v.id)) = Float64(in[$key])))
        else
            push!(body, :($(_local(v.id)) = Float64(get(in, $key, $(v.init)))))
        end
        clip!(v)
    end

    # depth first, so every variable is assigned before it is used
    seen = Dict{String,Int}(v.id => 2 for v in inputs)       # 1 visiting, 2 done
    function emit!(id)
        get(seen, id, 0) == 2 && return
        get(seen, id, 0) == 1 && error("$path: circular definition at $id")
        haskey(byid, id) || error("$path: undefined variable $id")
        seen[id] = 1
        v = vars[byid[id]]
        if haskey(funcs, id)
            f = funcs[id]
            foreach(r -> emit!(r[1]), f.ivs)
            _lookup!(body, f)
        elseif v.math !== nothing
            foreach(emit!, _math_refs!(String[], v.math))
            push!(body, :($(_local(id)) = $(_mathml(v.math))))
        else
            v.init === nothing && error("$path: $id has no value")
            push!(body, :($(_local(id)) = $(v.init)))
        end
        clip!(v)
        seen[id] = 2
    end
    foreach(v -> emit!(v.id), outputs)

    result = Expr(:tuple, Expr(:parameters,
                  (Expr(:kw, Symbol(v.name), _local(v.id)) for v in outputs)...))
    push!(body, :(return $result))
    here = @__MODULE__
    body = map(b -> _qualify(b, here), body)

    quote
        function $name(in::NamedTuple = NamedTuple())
            $(body...)
        end
        $here.daveml_inputs(::typeof($name)) = $innames
        $here.daveml_outputs(::typeof($name)) = $outnames
        $name
    end
end

# Point helper calls at this module, so the code also works where the caller has not imported them.
function _qualify(ex, here)
    ex isa Expr || return ex
    args = Any[_qualify(a, here) for a in ex.args]
    if ex.head === :call && args[1] isa Symbol && startswith(String(args[1]), "_dml_")
        args[1] = GlobalRef(here, args[1])
    end
    Expr(ex.head, args...)
end

"`@daveml name path` compiles the model at `path` into function `name` where it is written."
macro daveml(name::Symbol, path)
    p = abspath(Core.eval(__module__, path))
    include_dependency(p)
    esc(daveml_expr(name, p))
end
