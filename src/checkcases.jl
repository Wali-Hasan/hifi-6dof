# NASA NESC atmospheric check cases (NASA/TM-2015-218675) and a harness to compare against them.
# Case definitions: https://nescacademy.nasa.gov/flightsim/2015/atmospheric/acc01 ... acc16
# Reference signals keep NASA's column names and units (ft, deg, ft/s, deg/s).
export CheckCase, Reference, Cannonball, Brick,
       atmos_case, atmos_cases, reference_sims, load_reference, load_references, run_case,
       trajectory_signals, compare, nearest, spread, neighbour_spread

const NASA_CASE_DIR = normpath(joinpath(@__DIR__, "..", "data", "nasa", "cases", "Atmospheric_checkcases"))

# ---- vehicles ----

"Sphere with constant drag. No moments."
struct Cannonball <: Vehicle
    mp::MassProps
    S::Float64
    CD::Float64
end

# data/nasa/models/cannonball_inertia.dml: XMASS 1.0 slug, XIXX = XIYY = XIZZ = 3.6 slug ft2
# data/nasa/models/cannonball_aero.dml: SWING 0.1963495 ft2, CD 0.1 (case 1 sets CD to 0)
Cannonball(CD = 0.1) = Cannonball(
    MassProps(1.0 * SLUG, Mat3(Diagonal(SVector(3.6, 3.6, 3.6) * SLUGFT2))), 0.1963495 * FT^2, CD)

massprops(v::Cannonball, t) = v.mp
@inline function loads(v::Cannonball, u, fc::FlightCondition, t)
    F = fc.V > 1e-9 ? (-fc.qbar * v.S * v.CD / fc.V) * fc.v_air_b : zero(Vec3)
    (F, zero(Vec3))
end

"""
Drag-free brick with rate damping. `rates` picks what the damping sees:
`:inertial` (body rate relative to ECI) or `:local` (relative to the local NED frame).
"""
struct Brick <: Vehicle
    mp::MassProps
    S::Float64
    b::Float64
    c::Float64
    Clp::Float64
    Cmq::Float64
    Cnr::Float64
    local_rates::Bool
end

# data/nasa/models/brick_inertia.dml: XMASS 0.155404754 slug, J 0.00189422, 0.006211019, 0.007194665 slug ft2
# data/nasa/models/brick_aero.dml: SWING 0.22222 ft2, BSPAN 0.33333 ft, CBAR 0.66667 ft, CLP = CMQ = CNR = -1
# The file also has CD = 0.01, but the case 2 and 3 pages set CD = 0, so there is no force here.
function Brick(; damping = 0.0, rates::Symbol = :local)
    rates in (:inertial, :local) || throw(ArgumentError("rates must be :inertial or :local"))
    J = Mat3(Diagonal(SVector(0.00189422, 0.006211019, 0.007194665) * SLUGFT2))
    Brick(MassProps(0.155404754 * SLUG, J), 0.22222 * FT^2, 0.33333 * FT, 0.66667 * FT,
          -damping, -damping, -damping, rates === :local)
end

massprops(v::Brick, t) = v.mp
@inline function loads(v::Brick, u, fc::FlightCondition, t)
    w = v.local_rates ? fc.omega_n : fc.omega_i
    V = max(fc.V, 0.5 * FT)                       # VRW minValue in brick_aero.dml
    k = fc.qbar * v.S / (2V)
    M = SVector(k * v.b^2 * v.Clp * w[1], k * v.c^2 * v.Cmq * w[2], k * v.b^2 * v.Cnr * w[3])
    (zero(Vec3), M)
end

# ---- cases ----

"One check case. `folder` is inside NASA_CASE_DIR (or an absolute path). `controller(t, x, fc)` returns u."
struct CheckCase{V<:Vehicle,E<:Environment,C}
    name::String
    folder::String
    vehicle::V
    env::E
    x0::State
    duration::Float64    # s
    dt::Float64          # s
    controller::C
end
CheckCase(name, folder, vehicle, env, x0; duration = 30.0, dt = 0.01, controller = (t, x, fc) -> nothing) =
    CheckCase(name, folder, vehicle, env, x0, Float64(duration), Float64(dt), controller)

"Replace the body rate of x0 (ECI and ECEF line up at t = 0) so it is zero relative to the Earth."
function at_rest_wrt_earth(env::Environment, x0::State)
    q = SVector(x0[7], x0[8], x0[9], x0[10])
    w = qrot(qconj(q), SVector(0.0, 0.0, env.earth.omega))
    State(x0[1], x0[2], x0[3], x0[4], x0[5], x0[6], x0[7], x0[8], x0[9], x0[10], w[1], w[2], w[3])
end

const ATMOS_FOLDERS = ("Atmos_01_DroppedSphere", "Atmos_02_TumblingBrickNoDamping",
    "Atmos_03_TumblingBrickDamping", "Atmos_04_DroppedSphereRoundNonRotation",
    "Atmos_05_DroppedSphereRoundRotation", "Atmos_06_DroppedSphereEllipsoidalNoWind",
    "Atmos_07_DroppedSphereSteadyWind", "Atmos_08_DroppedSphere2DWindShear",
    "Atmos_09_EastwardCannonball", "Atmos_10_NorthwardCannonball")

# F-16 cases: folder, duration from the case page (s). Sim 5 files of 13.x run longer.
const F16_CASE_DATA = (
    (11, "Atmos_11_TrimCheckSubsonicF16", 180.0),
    (12, "Atmos_12_TrimCheckSupersonicF16", 180.0),
    (13.1, "Atmos_13p1_SubsonicAltitudeChangeF16", 20.0),
    (13.2, "Atmos_13p2_SubsonicAirspeedChangeF16", 20.0),
    (13.3, "Atmos_13p3_SubsonicHeadingChangeF16", 30.0),
    (13.4, "Atmos_13p4_SubsonicLateralSideStepF16", 60.0),
    (15, "Atmos_15_CircleNorthPole", 180.0),
    (16, "Atmos_16_CircleEquatorDateLine", 180.0))
const ATMOS_IDS = (1:10..., first.(F16_CASE_DATA)...)

# Initial state from the case pages, trimmed wings level as NASA's README describes. Commands hold
# the trim state except for one step:
#   13.1 altitude +100 ft at 5 s        13.3 course +15 deg at 15 s
#   13.2 speed -5 KEAS at 5 s           13.4 track 2000 ft to the right at 20 s
# Two conflicts in NASA's text. 13.2: the page says -5 KEAS, the README -10; sims 4 and 5 fly -5 and
# sim 2 flies -10 (keas_step = -10 reproduces it). 13.4: the README says "left" and then "to the right";
# the page and the data say right.
function _f16_case(n, folder, duration; keas_step = -5.0)
    env = Environment(WGS84)
    lat, lon, alt_ft, v, course =
        n == 15 ? (89.95, -45.0, 10000.0, SVector(0.0, 563.643, 0.0), 90.0) :
        n == 16 ? (0.0, -179.95, 10000.0, SVector(563.643, 0.0, 0.0), 0.0) :
        n == 12 ? (36.01916667, -75.67444444, 30013.0, SVector(1414.213562, 1414.213562, 0.0), 45.0) :
                  (36.01916667, -75.67444444, 10013.0, SVector(400.0, 400.0, 0.0), 45.0)
    trim = f16_trim(env; lat = lat * DEG, lon = lon * DEG, alt = alt_ft * FT, v_ned = v * FT)
    hold(u) = (t, x, fc) -> u
    step(t, name, value) = F16Autopilot(trim; changes = [(t, name, value)])
    controller = n == 11 || n == 12 ? hold(trim.u) :
                 n == 13.1 ? step(5.0, :alt_ft, alt_ft + 100) :
                 n == 13.2 ? step(5.0, :keas, trim.keas + keas_step) :
                 n == 13.3 ? step(15.0, :course_deg, course + 15) :
                 n == 13.4 ? step(20.0, :lateral_offset_ft, 2000.0) :
                             F16Circumnavigator(trim; pole = n == 15)
    CheckCase("Case $n: " * split(folder, '_'; limit = 3)[3], folder, F16(), env, trim.x0;
              duration, controller)
end

# Case 7: 20 ft/s from due west, so the air moves east. Case 8: (0.003 h - 20) ft/s, h in ft MSL,
# positive from the west. Wind is NED, m/s.
@inline steady_west_wind(alt, t) = SVector(0.0, 20.0 * FT, 0.0)
@inline shear_wind(alt, t) = SVector(0.0, (0.003 * (alt / FT) - 20.0) * FT, 0.0)

"""
    atmos_case(n; rates = :local, keas_step = -5.0)

NASA atmospheric case n: 1 to 12, 13.1 to 13.4, 15 or 16. `rates` only matters for case 3 (see
`Brick`), `keas_step` only for case 13.2.
"""
function atmos_case(n::Real; rates::Symbol = :local, keas_step = -5.0)
    n in ATMOS_IDS || throw(ArgumentError("atmospheric cases are $(join(ATMOS_IDS, ", "))"))
    if n > 10
        return _f16_case(only(filter(c -> c[1] == n, F16_CASE_DATA))...; keas_step)
    end
    n = Int(n)
    folder = ATMOS_FOLDERS[n]
    drop = 30000FT
    # Initial rates on the NASA pages are relative to the local NED frame (errata to report page 56).
    # The vehicle starts at rest, so NED and ECEF are the same frame for cases 1 to 8.
    tumble = SVector(9.995821927, 20.0, 30.0) * DEG          # 10, 20, 30 deg/s relative to ECI
    still = SVector(-0.004178073, 0.0, 0.0) * DEG            # zero relative to ECI
    mk(veh, env; kw...) = CheckCase("Case $n: " * folder[10:end], folder, veh, env,
                                    initial_state(env; kw...))
    n == 1 && return mk(Cannonball(0.0), Environment(WGS84); alt = drop, omega_n = still)
    n == 2 && return mk(Brick(), Environment(WGS84); alt = drop, omega_n = tumble)
    # Case 3 damping: brick_aero.dml defines the damping rate "w.r.t. airmass", so it is relative to the
    # Earth here. NASA's sims split: 5 and 6 do the same (they end at Earth rate relative to ECI), while
    # 1, 2 and 4 decay to zero relative to ECI. rates = :inertial reproduces that second group.
    n == 3 && return mk(Brick(damping = 1.0, rates = rates), Environment(WGS84); alt = drop, omega_n = tumble)
    # Case 4 page gives 10, 20, 30 (no Earth rotation); case 5 gives 9.995821927, 20, 30.
    n == 4 && return mk(Cannonball(), Environment(ROUND_FIXED); alt = drop,
                        omega_n = SVector(10.0, 20.0, 30.0) * DEG)
    n == 5 && return mk(Cannonball(), Environment(ROUND_ROTATING); alt = drop, omega_n = tumble)
    n == 6 && return mk(Cannonball(), Environment(WGS84); alt = drop, omega_n = still)
    n == 7 && return mk(Cannonball(), Environment(WGS84; wind = steady_west_wind); alt = drop, omega_n = still)
    n == 8 && return mk(Cannonball(), Environment(WGS84; wind = shear_wind); alt = drop, omega_n = still)
    # Cases 9 and 10: the page lists 0, 0, 0 relative to NED, but every NASA sim starts with a rate
    # relative to ECI of exactly Earth rate, with no transport rate v/R. So it is zero relative to ECEF.
    env = Environment(WGS84)
    v, yaw = n == 9 ? (SVector(0.0, 1000.0, -1000.0) * FT, 90DEG) : (SVector(1000.0, 0.0, -1000.0) * FT, 0.0)
    x0 = at_rest_wrt_earth(env, initial_state(env; v_ned = v, euler = SVector(0.0, 0.0, yaw)))
    CheckCase("Case $n: " * folder[10:end], folder, Cannonball(), env, x0)
end
atmos_cases() = [atmos_case(n) for n in ATMOS_IDS]

"""
    run_case(case; dt = case.dt, continuous = false, sensor_rates = :ned)

The last two options test explanations for gaps to NASA's sims. They are not the baseline.
`continuous = true` evaluates the control law inside every RK4 stage instead of holding it for the step.
`sensor_rates = :ecef` feeds it body rates relative to the Earth instead of the local NED frame.
"""
function run_case(case::CheckCase; dt = case.dt, continuous = false, sensor_rates::Symbol = :ned)
    sensor_rates in (:ned, :ecef) || throw(ArgumentError("sensor_rates must be :ned or :ecef"))
    control = sensor_rates === :ned ? case.controller : _ecef_rate_control(case.controller)
    vehicle = continuous ? _ContinuousControl(case.vehicle, control) : case.vehicle
    simulate(vehicle, case.env, case.x0; dt = dt, tf = case.duration, controller = control)
end

struct _ContinuousControl{V<:Vehicle,C} <: Vehicle
    vehicle::V
    control::C
end
massprops(v::_ContinuousControl, t) = massprops(v.vehicle, t)
@inline loads(v::_ContinuousControl, u, fc::FlightCondition, t) =
    loads(v.vehicle, v.control(t, nothing, fc), fc, t)     # the F-16 controllers ignore x

_ecef_rate_control(control) = (t, x, fc) -> control(t, x, FlightCondition(fc.lat, fc.lon, fc.alt,
    fc.v_ned, fc.v_air_b, fc.V, fc.alpha, fc.beta, fc.mach, fc.qbar, fc.air, fc.euler, fc.omega_i,
    _rate_ecef(fc), fc.g))

# ---- reference data ----

"Time series of one NASA sim. `data` maps NASA column names to values."
struct Reference
    sim::Int
    t::Vector{Float64}
    data::Dict{String,Vector{Float64}}
    earth::Earth
end

case_path(case::CheckCase) = isabspath(case.folder) ? case.folder : joinpath(NASA_CASE_DIR, case.folder)

function sim_files(case::CheckCase)
    out = Pair{Int,String}[]
    for f in readdir(case_path(case); join = true)
        m = match(r"_sim_(\d+)\.csv$", f)
        m === nothing || push!(out, parse(Int, m[1]) => f)
    end
    sort!(out; by = first)
end
reference_sims(case::CheckCase) = first.(sim_files(case))

function load_reference(case::CheckCase, sim::Integer)
    files = sim_files(case)
    i = findfirst(p -> p.first == sim, files)
    i === nothing && throw(ArgumentError("no sim $sim for $(case.name)"))
    A, h = readdlm(files[i].second, ',', header = true)
    data = Dict{String,Vector{Float64}}()
    for (j, raw) in enumerate(vec(h))
        name = String(strip(string(raw)))
        col = view(A, :, j)
        # sim 5 repeats feVelocity_ft_s_Z; keep the first. Blank columns are skipped.
        (haskey(data, name) || !all(x -> x isa Real, col)) && continue
        data[name] = Float64.(col)
    end
    t = pop!(data, "time")
    # A column of zeros for gravity or density means the sim did not record it.
    for k in ("localGravity_ft_s2", "airDensity_slug_ft3", "speedOfSound_ft_s")
        haskey(data, k) && all(iszero, data[k]) && delete!(data, k)
    end
    Reference(sim, t, data, case.env.earth)
end
load_references(case::CheckCase) = [load_reference(case, s) for s in reference_sims(case)]

# ---- comparison ----

"Our trajectory under NASA's column names and units."
function trajectory_signals(tr::Trajectory, earth::Earth = WGS84)
    s = Dict{String,Vector{Float64}}()
    put(name, f) = (s[name] = [f(i) for i in eachindex(tr.t)])
    fc = tr.fc
    put("altitudeMsl_ft", i -> fc[i].alt / FT)
    put("latitude_deg", i -> fc[i].lat / DEG)
    put("longitude_deg", i -> fc[i].lon / DEG)
    for (k, ax) in enumerate(("X", "Y", "Z"))
        put("feVelocity_ft_s_" * ax, i -> fc[i].v_ned[k] / FT)
        put("eiPosition_ft_" * ax, i -> tr.x[i][k] / FT)
        put("eiVelocity_ft_s_" * ax, i -> tr.x[i][3+k] / FT)
        put("gePosition_ft_" * ax, i -> (earth_rotation(earth, tr.t[i]) * SVector(tr.x[i][1], tr.x[i][2], tr.x[i][3]))[k] / FT)
    end
    for (k, ax) in enumerate(("Roll", "Pitch", "Yaw"))
        put("eulerAngle_deg_" * ax, i -> fc[i].euler[k] / DEG)
        put("bodyAngularRateWrtEi_deg_s_" * ax, i -> fc[i].omega_i[k] / DEG)
    end
    put("localGravity_ft_s2", i -> norm(fc[i].g) / FT)
    put("airDensity_slug_ft3", i -> fc[i].air.rho / (SLUG / FT^3))
    put("speedOfSound_ft_s", i -> fc[i].air.a / FT)
    put("mach", i -> fc[i].mach)
    put("trueAirspeed_nmi_h", i -> fc[i].V / KT)
    s
end

iswrapped(name) = name in ("longitude_deg", "eulerAngle_deg_Yaw", "eulerAngle_deg_Roll")
wrap180(d) = rem(d, 360.0, RoundNearest)

"Linear interpolation of v(t) at tq, taking the short way round for wrapped angles."
function interp(t, v, tq, wrapped)
    j = clamp(searchsortedlast(t, tq), 1, length(t) - 1)
    a = clamp((tq - t[j]) / (t[j+1] - t[j]), 0.0, 1.0)
    d = v[j+1] - v[j]
    v[j] + a * (wrapped ? wrap180(d) : d)
end

"Resample onto times tq."
resample(t, data, tq) = Dict(k => [interp(t, v, x, iswrapped(k)) for x in tq] for (k, v) in data)

const EULER_NAMES = ("eulerAngle_deg_Roll", "eulerAngle_deg_Pitch", "eulerAngle_deg_Yaw")
const VEL_NAMES = ("feVelocity_ft_s_X", "feVelocity_ft_s_Y", "feVelocity_ft_s_Z")
const RATE_NAMES = ("bodyAngularRateWrtEi_deg_s_Roll", "bodyAngularRateWrtEi_deg_s_Pitch",
                    "bodyAngularRateWrtEi_deg_s_Yaw")

"Angle (deg) of the single rotation between two roll, pitch, yaw attitudes given in degrees."
rotation_angle(e1, e2) = quat_angle(euler_to_q((e1 .* DEG)...), euler_to_q((e2 .* DEG)...))
quat_angle(q1, q2) = 4 * asin(min(1.0, min(norm(q1 - q2), norm(q1 + q2)) / 2)) / DEG
matrix_angle(a, b) = 2 * asin(min(1.0, norm(a - b) / sqrt(8))) / DEG

# Body attitude relative to ECEF. NED turns with position, fastest near a pole, so two nearby
# aircraft there can share Euler angles and still point differently.
function ecef_attitude(lat, lon, e)
    body_to_ned = qmat(euler_to_q((e .* DEG)...))
    ecef_to_ned(lat * DEG, lon * DEG)' * body_to_ned
end

# Max absolute difference of two signal sets on the same times. Adds vector norms:
# position_ft, velocity_ft_s, attitude_deg, rate_deg_s.
function difference(a, b, earth::Earth)
    out = Dict{String,Float64}()
    for (k, va) in a
        haskey(b, k) || continue
        w = iswrapped(k)
        out[k] = maximum(abs(w ? wrap180(x - y) : x - y) for (x, y) in zip(va, b[k]))
    end
    has(names) = all(k -> haskey(a, k) && haskey(b, k), names)
    n = length(first(values(a)))
    if has(("latitude_deg", "longitude_deg", "altitudeMsl_ft"))
        pos(s, i) = geodetic_to_ecef(earth, s["latitude_deg"][i] * DEG, s["longitude_deg"][i] * DEG,
                                     s["altitudeMsl_ft"][i] * FT) / FT
        out["position_ft"] = maximum(norm(pos(a, i) - pos(b, i)) for i in 1:n)
    end
    for (key, names) in (("velocity_ft_s", VEL_NAMES), ("rate_deg_s", RATE_NAMES))
        has(names) && (out[key] = maximum(norm(SVector(ntuple(j -> a[names[j]][i] - b[names[j]][i], 3))) for i in 1:n))
    end
    if has(EULER_NAMES)
        e(s, i) = ntuple(j -> s[EULER_NAMES[j]][i], 3)
        out["attitude_deg"] = maximum(rotation_angle(e(a, i), e(b, i)) for i in 1:n)
        if haskey(out, "position_ft")
            q(s, i) = ecef_attitude(s["latitude_deg"][i], s["longitude_deg"][i], e(s, i))
            out["attitude_ecef_deg"] = maximum(matrix_angle(q(a, i), q(b, i)) for i in 1:n)
        end
    end
    out
end

"""
    compare(traj, ref) -> Dict(signal => max absolute difference)

Evaluated at the reference time stamps inside the run. `position_ft`, `velocity_ft_s`, `rate_deg_s`
are vector norms and `attitude_deg` is the single rotation angle (safe near gimbal lock) between the
attitudes relative to local NED. `attitude_ecef_deg` is the same angle between attitudes relative to ECEF.
"""
function compare(tr::Trajectory, ref::Reference)
    keep = findall(t -> t <= tr.t[end] + 1e-6, ref.t)
    ours = resample(tr.t, trajectory_signals(tr, ref.earth), ref.t[keep])
    difference(ours, Dict(k => v[keep] for (k, v) in ref.data), ref.earth)
end

"Same between two NASA sims, on the times of the coarser one so interpolation adds no error."
function compare(a::Reference, b::Reference)
    length(a.t) > length(b.t) && return compare(b, a)
    lo, hi = max(a.t[1], b.t[1]) - 1e-6, min(a.t[end], b.t[end]) + 1e-6
    keep = findall(t -> lo <= t <= hi, a.t)
    difference(Dict(k => v[keep] for (k, v) in a.data), resample(b.t, b.data, a.t[keep]), a.earth)
end

"Per signal: our difference to the closest NASA sim and which sim that is, as (value, sim)."
function nearest(tr::Trajectory, refs::AbstractVector{Reference})
    out = Dict{String,Tuple{Float64,Int}}()
    for r in refs, (k, d) in compare(tr, r)
        (!haskey(out, k) || d < out[k][1]) && (out[k] = (d, r.sim))
    end
    out
end

"Per signal: the largest difference between any two NASA sims."
function spread(refs::AbstractVector{Reference})
    out = Dict{String,Float64}()
    for i in eachindex(refs), j in i+1:lastindex(refs), (k, d) in compare(refs[i], refs[j])
        out[k] = max(d, get(out, k, 0.0))
    end
    out
end
spread(case::CheckCase) = spread(load_references(case))

"Per signal: each NASA sim's difference to its closest other sim, median over sims. A tighter yardstick."
function neighbour_spread(refs::AbstractVector{Reference})
    per = Dict{String,Vector{Float64}}()
    for a in refs
        best = Dict{String,Float64}()
        for b in refs
            a.sim == b.sim && continue
            for (k, d) in compare(a, b)
                best[k] = min(d, get(best, k, Inf))
            end
        end
        for (k, d) in best
            push!(get!(per, k, Float64[]), d)
        end
    end
    Dict(k => median(v) for (k, v) in per)
end
neighbour_spread(case::CheckCase) = neighbour_spread(load_references(case))
