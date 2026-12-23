# Rigid body equations of motion in the Earth centered inertial (ECI) frame.
#
# State x is an SVector{13}:
#   1:3   position, ECI, m
#   4:6   velocity, ECI, m/s
#   7:10  quaternion q_ib (body to ECI), scalar first
#   11:13 body angular rate relative to ECI, body axes, rad/s
#
# ECI and ECEF line up at t = 0. Body axes are x forward, y right, z down.
export Vehicle, MassProps, FlightCondition, State, flight_condition, loads, massprops, dynamics,
       initial_state

const State = SVector{13,Float64}

"""
A vehicle type implements two methods:
  massprops(veh, t) -> MassProps
  loads(veh, u, fc::FlightCondition, t) -> (F, M)
F is the force from air and engine in body axes (N). M is the moment about the center of mass (N m).
Gravitation is added by the simulator. `u` is whatever the controller returns.
"""
abstract type Vehicle end

struct MassProps
    m::Float64
    J::Mat3       # inertia tensor about the center of mass, kg m^2, off-diagonals are -Ixz etc.
    Jinv::Mat3
end
MassProps(m, J) = MassProps(m, J, inv(J))

"Everything an aero model, sensor or controller may need, worked out from the state."
struct FlightCondition
    lat::Float64            # rad, geodetic
    lon::Float64            # rad
    alt::Float64            # m above the reference surface
    v_ned::Vec3             # velocity over the ground, m/s
    v_air_b::Vec3           # velocity through the air, body axes, m/s
    V::Float64              # true airspeed, m/s
    alpha::Float64          # rad
    beta::Float64           # rad
    mach::Float64
    qbar::Float64           # Pa
    air::AirState
    euler::Vec3             # roll, pitch, yaw relative to NED, rad
    omega_i::Vec3           # body rate relative to ECI, body axes, rad/s
    omega_n::Vec3           # body rate relative to the local NED frame, body axes, rad/s
    omega_e::Vec3           # body rate relative to the Earth (ECEF), body axes, rad/s
    g::Vec3                 # gravitational acceleration, NED, m/s^2
end

function loads end
function massprops end

@inline earth_rotation(e::Earth, t) = (c = cos(e.omega * t); s = sin(e.omega * t);
    SMatrix{3,3}(c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0))      # ECI to ECEF

@inline function flight_condition(env::Environment, x::State, t)
    e = env.earth
    r_i = SVector(x[1], x[2], x[3]); v_i = SVector(x[4], x[5], x[6])
    q = SVector(x[7], x[8], x[9], x[10]); w_i = SVector(x[11], x[12], x[13])
    R_ei = earth_rotation(e, t)
    r_e = R_ei * r_i
    w_e = SVector(0.0, 0.0, e.omega)
    v_e = R_ei * v_i - cross(w_e, r_e)
    lat, lon, alt = ecef_to_geodetic(e, r_e)
    R_ne = ecef_to_ned(lat, lon)
    v_ned = R_ne * v_e
    R_nb = R_ne * R_ei * qmat(q)
    v_air_b = R_nb' * (v_ned - env.wind(alt, t))
    V = norm(v_air_b)
    alpha = V > 1e-9 ? atan(v_air_b[3], v_air_b[1]) : 0.0
    beta = V > 1e-9 ? asin(clamp(v_air_b[2] / V, -1.0, 1.0)) : 0.0
    air = env.atmosphere(alt, t)
    euler = SVector(atan(R_nb[3,2], R_nb[3,3]), -asin(clamp(R_nb[3,1], -1.0, 1.0)), atan(R_nb[2,1], R_nb[1,1]))
    # rate of the NED frame relative to ECI, in NED: Earth rate plus transport rate
    sl = sin(lat); d = sqrt(1 - e.e2 * sl^2)
    N = e.a / d; M = e.a * (1 - e.e2) / d^3
    w_ne = SVector(v_ned[2] / (N + alt), -v_ned[1] / (M + alt), -v_ned[2] * tan(lat) / (N + alt))
    w_eb = w_i - R_nb' * (R_ne * w_e)
    w_n = w_eb - R_nb' * w_ne
    FlightCondition(lat, lon, alt, v_ned, v_air_b, V, alpha, beta, V / air.a, 0.5 * air.rho * V^2,
                    air, euler, w_i, w_n, w_eb, R_ne * gravitation(e, r_e))
end

@inline function dynamics(veh::Vehicle, env::Environment, x::State, u, t)
    fc = flight_condition(env, x, t)
    F, M = loads(veh, u, fc, t)
    mp = massprops(veh, t)
    v_i = SVector(x[4], x[5], x[6])
    q = SVector(x[7], x[8], x[9], x[10]); w = SVector(x[11], x[12], x[13])
    R_ei = earth_rotation(env.earth, t)
    g_i = R_ei' * gravitation(env.earth, R_ei * SVector(x[1], x[2], x[3]))
    a_i = qmat(q) * F / mp.m + g_i
    qd = 0.5 * qmul(q, SVector(0.0, w[1], w[2], w[3]))
    wd = mp.Jinv * (M - cross(w, mp.J * w))
    vcat(v_i, a_i, qd, wd)
end

"""
Inertial state at t = 0 from geodetic position (rad, m), ground velocity in NED (m/s),
Euler angles (roll, pitch, yaw, rad) and body rate relative to the local NED frame (rad/s).
"""
function initial_state(env::Environment; lat = 0.0, lon = 0.0, alt = 0.0, v_ned = zeros(Vec3),
                       euler = zeros(Vec3), omega_n = zeros(Vec3))
    e = env.earth
    r = geodetic_to_ecef(e, lat, lon, alt)
    R_ne = ecef_to_ned(lat, lon)
    w_e = SVector(0.0, 0.0, e.omega)
    v = R_ne' * v_ned + cross(w_e, r)
    q_nb = euler_to_q(euler...)
    q_ib = qnormalize(qmul(mat_to_q(R_ne'), q_nb))
    R_nb = qmat(q_nb)
    sl = sin(lat); d = sqrt(1 - e.e2 * sl^2)
    N = e.a / d; M = e.a * (1 - e.e2) / d^3
    w_ne = SVector(v_ned[2] / (N + alt), -v_ned[1] / (M + alt), -v_ned[2] * tan(lat) / (N + alt))
    w = omega_n + R_nb' * (R_ne * w_e + w_ne)
    State(vcat(r, v, q_ib, w))
end

"Quaternion q_ab from the rotation matrix R_ab (Shepperd's method)."
function mat_to_q(R)
    t = tr(R)
    if t >= max(R[1,1], R[2,2], R[3,3])
        w = sqrt(1 + t) / 2
        SVector(w, (R[3,2] - R[2,3]) / 4w, (R[1,3] - R[3,1]) / 4w, (R[2,1] - R[1,2]) / 4w)
    elseif R[1,1] >= R[2,2] && R[1,1] >= R[3,3]
        x = sqrt(1 + 2R[1,1] - t) / 2
        SVector((R[3,2] - R[2,3]) / 4x, x, (R[1,2] + R[2,1]) / 4x, (R[1,3] + R[3,1]) / 4x)
    elseif R[2,2] >= R[3,3]
        y = sqrt(1 + 2R[2,2] - t) / 2
        SVector((R[1,3] - R[3,1]) / 4y, (R[1,2] + R[2,1]) / 4y, y, (R[2,3] + R[3,2]) / 4y)
    else
        z = sqrt(1 + 2R[3,3] - t) / 2
        SVector((R[2,1] - R[1,2]) / 4z, (R[1,3] + R[3,1]) / 4z, (R[2,3] + R[3,2]) / 4z, z)
    end
end
