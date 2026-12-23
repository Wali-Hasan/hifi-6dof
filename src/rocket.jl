# Prometheus, Western Engineering Rocketry Team, Spaceport America Cup, 24 June 2022.
# Vehicle data from the RocketPy example docs/examples/prometheus_2022_flight_sim.ipynb
# (RocketPy team, MIT license, data/prometheus/RocketPy_LICENSE). Flight data courtesy of the
# Western Engineering Rocketry Team. Motor curve: Cesaroni 7579M1520-P.
#
# Stations `s` are meters from the motor nozzle toward the nose. Body x = s - s_cm.
#
# Modelling assumptions:
#   - Propellant is a solid cylinder (R 0.064 m, h 0.548 m) of uniform, falling density.
#   - Mass flow is proportional to thrust (constant exhaust velocity).
#   - Dry motor is a point mass (as in the notebook).
#   - Thrust is the .eng curve as is: no nozzle pressure correction for altitude.
# Variable mass terms left out:
#   - Jet damping, about mdot*l^2 = 0.76 kg/s * (0.75 m)^2 = 0.4 N m s, against about 7 N m s of
#     aerodynamic pitch damping at 200 m/s.
#   - Jdot*w, about 0.4 N m s, same order.
#   - Center of mass motion inside the body (0.1 m in 4.9 s, about 0.02 m/s).
export Rocket, prometheus, fly_rocket, rocket_trajectory, static_margin, total_impulse,
       rocket_air, baro_height

# .eng thrust curve (s, N), with the implied (0, 0) first point
const M1520_T = (0.0, 0.04, 0.082, 0.176, 0.748, 1.652, 2.676, 3.89, 4.399, 4.616, 4.877, 4.897)
const M1520_F = (0.0, 1427.795, 1706.389, 1620.489, 1734.249, 1827.113, 1715.676, 1423.152,
                 1404.579, 661.661, 69.649, 0.0)
const M1520_I = ntuple(length(M1520_T)) do i    # cumulative impulse at each point, N s
    s = 0.0
    for k in 2:i
        s += (M1520_F[k] + M1520_F[k-1]) / 2 * (M1520_T[k] - M1520_T[k-1])
    end
    s
end

# Drag coefficient by Mach, straight lines between these points, held flat outside
const PROM_CD_M = (0.15, 0.45, 0.77, 0.82, 0.88, 0.94, 0.99, 1.04, 1.24, 1.33, 1.49)
const PROM_CD = (0.422, 0.38, 0.32, 0.30, 0.30, 0.32, 0.37, 0.44, 0.43, 0.42, 0.39)

const PROM_R = 0.06985                  # body radius, m
const PROM_D = 2PROM_R
const PROM_S = pi * PROM_R^2            # reference area, m^2
const PROM_M_STRUCT = 13.93             # without motor, kg
const PROM_S_STRUCT = 0.9549            # center of mass without motor, station m
const PROM_J_TRANS = 4.87               # kg m^2, without motor
const PROM_J_AXIAL = 0.05
const PROM_M_CASE = 2.981               # empty motor, kg
const PROM_M_PROP = 3.737
const PROM_S_MOTOR = 0.274              # propellant and case center, station m
const PROM_R_GRAIN = 0.064
const PROM_H_GRAIN = 0.548
# Von Karman nose, length 0.742 m, tip at station 2.229: Barrowman slope 2, CP half way
const PROM_NOSE_CNA = 2.0
const PROM_NOSE_S = 2.229 - 0.5 * 0.742
# Three trapezoidal fins
const FIN_N = 3
const FIN_SPAN = 0.13
const FIN_CR = 0.268
const FIN_CT = 0.136
const FIN_SWEEP = 0.066                 # leading edge sweep length
const FIN_LE = 0.273                    # root leading edge station
const FIN_MIDCHORD = hypot(FIN_SPAN, FIN_SWEEP + (FIN_CT - FIN_CR) / 2)
const PROM_FIN_S = FIN_LE - (FIN_SWEEP / 3 * (FIN_CR + 2FIN_CT) / (FIN_CR + FIN_CT) +
                             (FIN_CR + FIN_CT - FIN_CR * FIN_CT / (FIN_CR + FIN_CT)) / 6)

const PROM_SITE = (lat = 32.939377 * DEG, lon = -106.911986 * DEG, alt = 1401.0)
const PROM_RAIL = 5.18
const PROM_UPPER_BUTTON = 0.69          # station; the rail stops guiding when this leaves
# Mean of both flight computers' pad samples (t < 0). Temperature is the sensor on the board,
# which is probably warmer than the air outside.
const PROM_PAD_P = 86391.0              # Pa
const PROM_PAD_T = 273.15 + 33.7        # K
const PROM_LAPSE = 0.0065               # K/m, assumed (US 1976 troposphere value)

"""
Prometheus with its dispersion factors. Immutable, so one instance per Monte Carlo sample is cheap.
`T_pad = NaN` means use the core's US 1976 atmosphere as it is.
"""
struct Rocket <: Vehicle
    drag::Float64           # multiplier on Cd
    thrust::Float64         # multiplier on thrust (propellant mass unchanged)
    burn::Float64           # multiplier on burn time, total impulse unchanged
    m_struct::Float64       # airframe mass without motor, kg
    s_struct::Float64       # its center of mass station, m
    cna::Float64            # multiplier on normal force slopes
    thrust_pitch::Float64   # thrust misalignment, rad, positive tips thrust toward -z
    thrust_yaw::Float64     # rad, positive tips thrust toward +y
    T_pad::Float64          # air temperature at the pad, K
    p_pad::Float64          # air pressure at the pad, Pa
    density::Float64        # multiplier on air density
end

"Constant wind, stored as the air velocity in NED north and east, m/s."
struct SteadyWind
    n::Float64
    e::Float64
end
@inline (w::SteadyWind)(alt, t) = SVector(w.n, w.e, 0.0)

struct Launch
    lat::Float64            # rad
    lon::Float64            # rad
    alt::Float64            # m
    inclination::Float64    # rad above horizontal
    heading::Float64        # rad from north
    travel::Float64         # guided distance on the rail, m
end

"""
    prometheus(; kw...) -> (vehicle, env, launch)

Multipliers (1 is nominal): `drag`, `thrust`, `burn_time`, `mass` (airframe), `cna`, `density`.
Offsets (0 is nominal): `mass_offset` kg, `cm_offset` m toward the nose, `d_inclination`,
`d_heading`, `thrust_pitch`, `thrust_yaw` (rad), `dT` K, `dp` Pa.
Wind: `wind_speed` m/s from the direction `wind_from` (rad from north). No wind was measured on launch day.
`atmosphere = :logged` uses the logged pad temperature and pressure, `:us76` the standard day.
"""
function prometheus(; drag = 1.0, thrust = 1.0, burn_time = 1.0, mass = 1.0, mass_offset = 0.0,
                    cm_offset = 0.0, cna = 1.0, wind_speed = 0.0, wind_from = 0.0,
                    d_inclination = 0.0, d_heading = 0.0, thrust_pitch = 0.0, thrust_yaw = 0.0,
                    atmosphere::Symbol = :logged, dT = 0.0, dp = 0.0, density = 1.0)
    atmosphere in (:logged, :us76) || throw(ArgumentError("atmosphere must be :logged or :us76"))
    T_pad, p_pad = if atmosphere === :logged
        PROM_PAD_T + dT, PROM_PAD_P + dp
    elseif dT == 0 && dp == 0
        NaN, NaN
    else
        std = Hifi6DOF.atmosphere(PROM_SITE.alt)    # the keyword shadows the function name
        std.T + dT, std.p + dp
    end
    veh = Rocket(drag, thrust, burn_time, PROM_M_STRUCT * mass + mass_offset,
                 PROM_S_STRUCT + cm_offset, cna, thrust_pitch, thrust_yaw, T_pad, p_pad, density)
    env = Environment(WGS84; wind = SteadyWind(-wind_speed * cos(wind_from), -wind_speed * sin(wind_from)),
                      atmosphere = RocketAir(veh))
    launch = Launch(PROM_SITE.lat, PROM_SITE.lon, PROM_SITE.alt, 80DEG + d_inclination,
                    75DEG + d_heading, PROM_RAIL - PROM_UPPER_BUTTON)
    (vehicle = veh, env = env, launch = launch)
end

@inline burn_end(v::Rocket) = M1520_T[end] * v.burn

"Thrust (N) and propellant mass left (kg) at time t."
@inline function motor_state(v::Rocket, t)
    tm = t / v.burn
    tm <= 0 && return (0.0, PROM_M_PROP)
    tm >= M1520_T[end] && return (0.0, 0.0)
    i = 1
    @inbounds while tm > M1520_T[i+1]
        i += 1
    end
    @inbounds begin
        d = tm - M1520_T[i]
        F = M1520_F[i] + (M1520_F[i+1] - M1520_F[i]) * d / (M1520_T[i+1] - M1520_T[i])
        I = M1520_I[i] + (M1520_F[i] + F) / 2 * d
        (F * v.thrust / v.burn, PROM_M_PROP * (1 - I / M1520_I[end]))
    end
end

"Total impulse, N s."
total_impulse(v::Rocket) = M1520_I[end] * v.thrust

"Mass (kg), center of mass station (m), axial and transverse inertia (kg m^2)."
@inline function mass_state(v::Rocket, t)
    mp = motor_state(v, t)[2]
    ms = v.m_struct
    m = ms + PROM_M_CASE + mp
    scm = (ms * v.s_struct + (PROM_M_CASE + mp) * PROM_S_MOTOR) / m
    k = ms / PROM_M_STRUCT      # airframe inertia scales with its mass
    Jx = PROM_J_AXIAL * k + mp * PROM_R_GRAIN^2 / 2
    Jt = PROM_J_TRANS * k + ms * (v.s_struct - scm)^2 + PROM_M_CASE * (PROM_S_MOTOR - scm)^2 +
         mp * ((3PROM_R_GRAIN^2 + PROM_H_GRAIN^2) / 12 + (PROM_S_MOTOR - scm)^2)
    (m, scm, Jx, Jt)
end

@inline function massprops(v::Rocket, t)
    m, _, Jx, Jt = mass_state(v, t)
    MassProps(m, Mat3(Jx, 0, 0, 0, Jt, 0, 0, 0, Jt), Mat3(1 / Jx, 0, 0, 0, 1 / Jt, 0, 0, 0, 1 / Jt))
end

@inline function prom_cd(M)
    M <= PROM_CD_M[1] && return PROM_CD[1]
    M >= PROM_CD_M[end] && return PROM_CD[end]
    i = 1
    @inbounds while M > PROM_CD_M[i+1]
        i += 1
    end
    @inbounds PROM_CD[i] + (PROM_CD[i+1] - PROM_CD[i]) * (M - PROM_CD_M[i]) / (PROM_CD_M[i+1] - PROM_CD_M[i])
end

"Barrowman fin set slope per rad, with the same compressibility rule as RocketPy."
@inline function fin_cna(M)
    b2 = M < 0.8 ? 1 - M^2 : M < 1.1 ? 0.36 : M^2 - 1
    4FIN_N * (FIN_SPAN / PROM_D)^2 / (1 + sqrt(1 + b2 * (2FIN_MIDCHORD / (FIN_CR + FIN_CT))^2)) *
        (1 + PROM_R / (FIN_SPAN + PROM_R))
end

"Static margin in body diameters (calibers)."
function static_margin(v::Rocket, t, mach = 0.0)
    scm = mass_state(v, t)[2]
    cf = fin_cna(mach)
    scp = (PROM_NOSE_CNA * PROM_NOSE_S + cf * PROM_FIN_S) / (PROM_NOSE_CNA + cf)
    (scm - scp) / PROM_D
end

"Air at altitude h (m) as the rocket sees it."
@inline function rocket_air(v::Rocket, h)
    std = atmosphere(h)
    if isnan(v.T_pad)
        T, p, a = std.T, std.p, std.a
    else
        T = v.T_pad - PROM_LAPSE * (h - PROM_SITE.alt)
        p = v.p_pad * (T / v.T_pad)^(US76_G0 / (GAS_R * PROM_LAPSE))
        a = sqrt(1.4 * GAS_R * T)
    end
    AirState(T, p, v.density * p / (GAS_R * T), a)
end

"The rocket's air as an Environment atmosphere, so Mach and dynamic pressure match the day."
struct RocketAir
    v::Rocket
end
@inline (a::RocketAir)(alt, t) = rocket_air(a.v, alt)

"Altitude a flight computer would report for pressure p: inverse of the US 1976 troposphere."
@inline function baro_height(p)
    H = US76_T[1] / 0.0065 * (1 - (p / US76_P[1])^(GAS_R * 0.0065 / US76_G0))
    US76_R0 * H / (US76_R0 - H)
end

# Normal force and its moment from one surface at body position x, using the local flow there
@inline function surface_load(vair, w, x, rho, cna)
    vx = vair[1]; vy = vair[2] + w[3] * x; vz = vair[3] - w[2] * x
    vt = sqrt(vy^2 + vz^2)
    vt < 1e-9 && return (zeros(Vec3), zeros(Vec3))
    N = 0.5 * rho * (vx^2 + vt^2) * PROM_S * cna * atan(vt, vx)
    F = SVector(0.0, -N * vy / vt, -N * vz / vt)
    (F, SVector(0.0, -x * F[3], x * F[2]))
end

@inline function loads(v::Rocket, u, fc::FlightCondition, t)
    air = fc.air
    scm = mass_state(v, t)[2]
    T = motor_state(v, t)[1]
    M = fc.mach
    cd = v.drag * prom_cd(M) * (t < burn_end(v) ? 1.02 : 1.0)
    D = 0.5 * air.rho * fc.V^2 * PROM_S * cd
    sp, cp = sincos(v.thrust_pitch); sy, cy = sincos(v.thrust_yaw)
    Ft = T * SVector(cp * cy, cp * sy, -sp)
    Mt = SVector(0.0, scm * Ft[3], -scm * Ft[2])      # acts at the nozzle, x = -scm
    Fn, Mn = surface_load(fc.v_air_b, fc.omega_e, PROM_NOSE_S - scm, air.rho, v.cna * PROM_NOSE_CNA)
    Ff, Mf = surface_load(fc.v_air_b, fc.omega_e, PROM_FIN_S - scm, air.rho, v.cna * fin_cna(M))
    F = Ft + Fn + Ff + SVector(-copysign(D, fc.v_air_b[1]), 0.0, 0.0)
    (F, Mt + Mn + Mf)
end

"Unit vector up the rail, NED."
rail_direction(l::Launch) = SVector(cos(l.inclination) * cos(l.heading),
                                    cos(l.inclination) * sin(l.heading), -sin(l.inclination))

# One degree of freedom along the rail. Returns exit time and speed.
function rail_phase(v::Rocket, env::Environment, l::Launch, dt)
    u = rail_direction(l)
    r = geodetic_to_ecef(env.earth, l.lat, l.lon, l.alt)
    g = dot(ecef_to_ned(l.lat, l.lon) * gravitation(env.earth, r), u)
    w = dot(env.wind(l.alt, 0.0), u)
    air = env.atmosphere(l.alt, 0.0)
    function acc(t, V)
        T = motor_state(v, t)[1]
        va = V - w
        cd = v.drag * prom_cd(abs(va) / air.a) * (t < burn_end(v) ? 1.02 : 1.0)
        (T - 0.5 * air.rho * va * abs(va) * PROM_S * cd) / mass_state(v, t)[1] + g
    end
    t = 0.0; s = 0.0; V = 0.0
    while t < 5.0
        k1 = acc(t, V); k2 = acc(t + dt / 2, V + dt / 2 * k1)
        k3 = acc(t + dt / 2, V + dt / 2 * k2); k4 = acc(t + dt, V + dt * k3)
        Vn = max(V + dt / 6 * (k1 + 2k2 + 2k3 + k4), 0.0)    # pad holds it until thrust beats weight
        sn = s + dt / 2 * (V + Vn)
        if sn >= l.travel
            f = (l.travel - s) / (sn - s)
            return (t + f * dt, V + f * (Vn - V))
        end
        t += dt; s = sn; V = Vn
    end
    error("rocket did not leave the rail within 5 s")
end

# 6DOF state at rail exit. initial_state assumes t = 0, so turn it by the Earth angle at t.
function rail_exit_state(env::Environment, l::Launch, V, t)
    u = rail_direction(l)
    d = l.travel * u
    e = env.earth
    sl = sin(l.lat); q = sqrt(1 - e.e2 * sl^2)
    N = e.a / q; Mr = e.a * (1 - e.e2) / q^3
    x = initial_state(env; lat = l.lat + d[1] / (Mr + l.alt),
                      lon = l.lon + d[2] / ((N + l.alt) * cos(l.lat)), alt = l.alt - d[3],
                      v_ned = V * u, euler = SVector(0.0, l.inclination, l.heading))
    s, c = sincos(e.omega * t / 2)
    qz = SVector(c, 0.0, 0.0, s)
    r = qrot(qz, SVector(x[1], x[2], x[3])); v = qrot(qz, SVector(x[4], x[5], x[6]))
    qa = qmul(qz, SVector(x[7], x[8], x[9], x[10]))
    State(vcat(r, v, qa, SVector(x[11], x[12], x[13])))
end

"""
    fly_rocket(p; dt = 0.01, tmax = 120.0, observe = (t, x, fc) -> nothing)

Fly `p = prometheus(...)` up the rail and to apogee. `observe` sees every 6DOF step, starting at
rail exit. Does not allocate with the default observer. Speeds are relative to the ground,
heights are above the pad. `max_accel` is what an axial accelerometer minus 1 g would read.
"""
function fly_rocket(p; dt = 0.01, tmax = 120.0, observe::O = (t, x, fc) -> nothing) where {O}
    veh, env, l = p.vehicle, p.env, p.launch
    t_exit, V_exit = rail_phase(veh, env, l, dt / 10)
    t = t_exit
    x = rail_exit_state(env, l, V_exit, t)
    fc = flight_condition(env, x, t)
    observe(t, x, fc)
    tb = burn_end(veh)
    speed = norm(fc.v_ned)
    vmax = speed; amax = -Inf; mmax = 0.0
    v_burnout = NaN; h_burnout = NaN
    apogee = NaN; t_apogee = NaN
    while t < tmax
        x = step_rk4(veh, env, x, nothing, t, dt)
        tn = t + dt
        fn = flight_condition(env, x, tn)
        observe(tn, x, fn)
        sn = norm(fn.v_ned)
        vmax = max(vmax, sn)
        mmax = max(mmax, fn.mach)
        if tn < tb
            F, _ = loads(veh, nothing, fn, tn)
            amax = max(amax, F[1] / mass_state(veh, tn)[1] - US76_G0)
        elseif t < tb
            f = (tb - t) / dt
            v_burnout = speed + f * (sn - speed)
            h_burnout = fc.alt + f * (fn.alt - fc.alt) - l.alt
        end
        if fn.v_ned[3] >= 0         # vertical speed changed sign
            up = -fc.v_ned[3]
            tau = up / (up + fn.v_ned[3]) * dt
            apogee = fc.alt + up * tau / 2 - l.alt
            t_apogee = t + tau
            break
        end
        t = tn; fc = fn; speed = sn
    end
    (apogee = apogee, t_apogee = t_apogee, max_speed = vmax, max_mach = mmax, max_accel = amax,
     burnout_speed = v_burnout, burnout_height = h_burnout, t_exit = t_exit, exit_speed = V_exit)
end

"Like fly_rocket, and also returns the 6DOF samples from rail exit on."
function rocket_trajectory(p; dt = 0.01, tmax = 120.0)
    t = Float64[]; x = State[]; fc = FlightCondition[]
    summary = fly_rocket(p; dt, tmax, observe = (ti, xi, fi) -> (push!(t, ti); push!(x, xi); push!(fc, fi)))
    (summary = summary, t = t, x = x, fc = fc)
end
