# Monte Carlo over any vehicle. Each run gets its own random stream seeded from (seed, run index),
# so results are bit for bit the same for any number of threads and any run can be replayed alone.
export monte_carlo, run_rng, summarize, percentile_of

"Random stream for run `i`."
run_rng(seed::Integer, i::Integer) = Xoshiro(hash(i, hash(seed)))

"""
    monte_carlo(f, n; seed = 1, ntasks = Threads.nthreads())

Call `f(rng, i)` for i in 1:n and return the results in order. `f` draws its dispersions from `rng`,
flies one run and returns a small result (a number or NamedTuple), so memory does not grow with
trajectory length. Runs are handed out one at a time because their lengths differ.
"""
function monte_carlo(f::F, n::Integer; seed::Integer = 1, ntasks::Integer = Threads.nthreads()) where {F}
    n >= 1 || throw(ArgumentError("n must be at least 1"))
    first_result = f(run_rng(seed, 1), 1)
    out = Vector{typeof(first_result)}(undef, n)
    out[1] = first_result
    next = Threads.Atomic{Int}(2)
    @sync for _ in 1:ntasks
        Threads.@spawn while true
            i = Threads.atomic_add!(next, 1)
            i > n && break
            out[i] = f(run_rng(seed, i), i)
        end
    end
    out
end

"Mean, standard deviation, standard error of the mean, and 5, 50 and 95 percent points."
function summarize(v::AbstractVector{<:Real})
    s = std(v)
    (n = length(v), mean = mean(v), std = s, stderr = s / sqrt(length(v)),
     p05 = quantile(v, 0.05), p50 = quantile(v, 0.5), p95 = quantile(v, 0.95))
end

"Percent of samples at or below x. Says where a measured flight falls in the predicted spread."
percentile_of(v::AbstractVector{<:Real}, x::Real) = 100 * count(<=(x), v) / length(v)
