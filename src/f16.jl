# NASA's F-16: aero, engine, mass and control laws compiled from the DAVE-ML files, plus trim.
# See data/nasa/models/F16/F16_package/README/README.html for signs and reference trim.
export F16, f16_trim, F16Autopilot, F16Circumnavigator, f16_flight_computer, f16_guidance,
       f16_sensors, f16_keas, f16_control_trim

const F16_DML = joinpath(@__DIR__, "..", "data", "nasa", "models", "F16", "F16_package", "F16_S119_source")

@daveml _f16_aero joinpath(F16_DML, "F16_aero.dml")
@daveml _f16_prop joinpath(F16_DML, "F16_prop.dml")
@daveml _f16_inertia joinpath(F16_DML, "F16_inertia.dml")
@daveml _f16_control joinpath(F16_DML, "F16_control.dml")
@daveml _f16_gnc joinpath(F16_DML, "F16_gnc.dml")

"""
    F16(; cg = 25.0)

F-16 with the center of mass at `cg` percent of the mean chord. The control vector is
(elevator deg, aileron deg, rudder deg, power lever angle pct) with NASA's signs.
"""
struct F16 <: Vehicle
    mp::MassProps
    r_cm::Vec3      # center of mass from the moment reference center (35% chord), body, m
    S::Float64      # m^2
    b::Float64      # m
    c::Float64      # m
end

function F16(; cg = 25.0)
    i = _f16_inertia((vrsPositionOfCM = cg,))
    Ixy = i.bodyProductOfInertia_XY; Izx = i.bodyProductOfInertia_ZX; Iyz = i.bodyProductOfInertia_YZ
    # the file gives products of inertia, so the tensor takes their negatives
    J = SMatrix{3,3}(i.bodyMomentOfInertia_Roll, -Ixy, -Izx,
                     -Ixy, i.bodyMomentOfInertia_Pitch, -Iyz,
                     -Izx, -Iyz, i.bodyMomentOfInertia_Yaw) * SLUGFT2
    r = SVector(i.bodyPositionOfCmWrtMrc_X, i.bodyPositionOfCmWrtMrc_Y, i.bodyPositionOfCmWrtMrc_Z) * FT
    ref = _f16_aero((trueAirspeed = 500.0, angleOfAttack = 0.0, angleOfSideslip = 0.0,
                     bodyAngularRate_Roll = 0.0, bodyAngularRate_Pitch = 0.0, bodyAngularRate_Yaw = 0.0,
                     elevatorDeflection = 0.0, aileronDeflection = 0.0, rudderDeflection = 0.0))
    F16(MassProps(i.totalMass * SLUG, J), r, ref.referenceWingArea * FT^2,
        ref.referenceWingSpan * FT, ref.referenceWingChord * FT)
end

@inline massprops(veh::F16, t) = veh.mp

# Body rate relative to the Earth fixed frame: the NED relative rate plus the transport rate of the
# NED frame as the aircraft moves over the ellipsoid. Needs no Earth rotation rate.
@inline function _rate_ecef(fc::FlightCondition)
    sl = sin(fc.lat); d = sqrt(1 - WGS84.e2 * sl^2)
    N = WGS84.a / d; Mr = WGS84.a * (1 - WGS84.e2) / d^3
    w_ne = SVector(fc.v_ned[2] / (N + fc.alt), -fc.v_ned[1] / (Mr + fc.alt),
                   -fc.v_ned[2] * tan(fc.lat) / (N + fc.alt))
    fc.omega_n + qmat(euler_to_q(fc.euler[1], fc.euler[2], fc.euler[3]))' * w_ne
end

# The aero model gets the body rate relative to the Earth fixed frame. Its damping terms come from
# rotation relative to the air, and the air turns with the Earth, not with the aircraft's local NED
# frame or with inertial space. The DML and README just say "body rate". NASA's sim 5 appears to do
# the same: at a zero NED relative rate its aero roll and yaw moments are not quite zero.
@inline function loads(veh::F16, u, fc::FlightCondition, t)
    w = _rate_ecef(fc)
    a = _f16_aero((trueAirspeed = fc.V / FT, angleOfAttack = fc.alpha / DEG, angleOfSideslip = fc.beta / DEG,
                   bodyAngularRate_Roll = w[1], bodyAngularRate_Pitch = w[2], bodyAngularRate_Yaw = w[3],
                   elevatorDeflection = u[1], aileronDeflection = u[2], rudderDeflection = u[3]))
    p = _f16_prop((powerLeverAngle = u[4], altitudeMSL = fc.alt / FT, mach = fc.mach))
    qS = fc.qbar * veh.S
    F = qS * SVector(a.aeroBodyForceCoefficient_X, a.aeroBodyForceCoefficient_Y, a.aeroBodyForceCoefficient_Z) +
        LBF * SVector(p.thrustBodyForce_X, p.thrustBodyForce_Y, p.thrustBodyForce_Z)
    M = qS * SVector(veh.b * a.aeroBodyMomentCoefficient_Roll, veh.c * a.aeroBodyMomentCoefficient_Pitch,
                     veh.b * a.aeroBodyMomentCoefficient_Yaw) +
        FTLBF * SVector(p.thrustBodyMoment_Roll, p.thrustBodyMoment_Pitch, p.thrustBodyMoment_Yaw)
    # aero and thrust act at the moment reference center; move the moment to the center of mass
    (F, M - cross(veh.r_cm, F))
end

# ---- sensors and control laws (plain numbers, so a separate flight computer can call them) ----

"Knots equivalent airspeed."
@inline f16_keas(fc::FlightCondition) = fc.V * sqrt(fc.air.rho / atmosphere(0.0).rho) / KT

"""
    f16_sensors(fc) -> (alt_ft, keas, alpha_deg, beta_deg, roll_deg, pitch_deg, yaw_deg, p, q, r)

The ten feedback signals of NASA's control laws. p, q, r are rad/s relative to the local NED frame,
so they are zero in steady level flight.
"""
@inline f16_sensors(fc::FlightCondition) =
    (fc.alt / FT, f16_keas(fc), fc.alpha / DEG, fc.beta / DEG, fc.euler[1] / DEG, fc.euler[2] / DEG,
     fc.euler[3] / DEG, fc.omega_n[1], fc.omega_n[2], fc.omega_n[3])

"""
    f16_flight_computer(alt_ft, keas, alpha_deg, beta_deg, roll_deg, pitch_deg, yaw_deg, p, q, r,
                        keas_cmd, alt_cmd_ft, course_cmd_deg, latdev_ft, throttle_trim, stick_trim)
        -> (elevator_deg, aileron_deg, rudder_deg, power_lever_pct)

F16_control.dml with the autopilot on. Sensor angles are degrees and rates rad/s.
"""
function f16_flight_computer(alt, keas, alpha, beta, roll, pitch, yaw, p, q, r,
                             keas_cmd, alt_cmd, course_cmd, latdev, throttle_trim, stick_trim)
    y = _f16_control((altitudeMsl = alt, equivalentAirspeed = keas, angleOfAttack = alpha,
                      angleOfSideslip = beta, eulerAngle_Roll = roll, eulerAngle_Pitch = pitch,
                      eulerAngle_Yaw = yaw, bodyAngularRate_Roll = p, bodyAngularRate_Pitch = q,
                      bodyAngularRate_Yaw = r, equivalentAirspeedCommand = keas_cmd,
                      altitudeMslCommand = alt_cmd, trueBaseCourseCommand = course_cmd,
                      lateralDeviationError = latdev, trimmedPilotControl_throttle = throttle_trim,
                      trimmedPilotControl_long = stick_trim, pilotControl_throttle = 0.0,
                      pilotControl_long = 0.0, pilotControl_lat = 0.0, pilotControl_yaw = 0.0,
                      stabilityAugmentationOn_disc = 1.0, autopilotOn_disc = 1.0))
    (y.elevatorDeflection, y.aileronDeflection, y.rudderDeflection, y.powerLeverAngle)
end

"""
    f16_guidance(alt_ft, keas, alpha_deg, beta_deg, roll_deg, pitch_deg, yaw_deg, p, q, r,
                 lat_deg, lon_deg, pole, keas_cmd, alt_cmd_ft, throttle_trim, stick_trim)
        -> (elevator_deg, aileron_deg, rudder_deg, power_lever_pct)

F16_gnc.dml with the autopilot on. `pole` = 1 circles the North Pole, 0 the equator / date line point.
"""
function f16_guidance(alt, keas, alpha, beta, roll, pitch, yaw, p, q, r,
                      lat, lon, pole, keas_cmd, alt_cmd, throttle_trim, stick_trim)
    y = _f16_gnc((altitudeMsl = alt, equivalentAirspeed = keas, angleOfAttack = alpha,
                  angleOfSideslip = beta, eulerAngle_Roll = roll, eulerAngle_Pitch = pitch,
                  eulerAngle_Yaw = yaw, bodyAngularRate_Roll = p, bodyAngularRate_Pitch = q,
                  bodyAngularRate_Yaw = r, geLatitude = lat, geLongitude = lon,
                  selectCircumnavigator_disc = pole, equivalentAirspeedCommand = keas_cmd,
                  altitudeMslCommand = alt_cmd, trimmedPilotControl_throttle = throttle_trim,
                  trimmedPilotControl_long = stick_trim, pilotControl_throttle = 0.0,
                  pilotControl_long = 0.0, pilotControl_lat = 0.0, pilotControl_yaw = 0.0,
                  stabilityAugmentationOn_disc = 1.0, autopilotOn_disc = 1.0))
    (y.elevatorDeflection, y.aileronDeflection, y.rudderDeflection, y.powerLeverAngle)
end

"""
    f16_control_trim(trim) -> (throttle_trim, stick_trim)

Values for the control law's two trim inputs such that at the trim point, with commands equal to the
current state, it returns the trim elevator and throttle. The law's design pitch and alpha
(2.6538 deg) are not quite this simulator's trim, and these inputs absorb that difference.
"""
function f16_control_trim(trim)
    s = trim.sensors
    el, _, _, pla = f16_flight_computer(s..., s[2], s[1], trim.course_deg, 0.0, 0.5, 0.0)
    (0.5 + (trim.throttle - pla) / 100, (el - trim.elevator) / 25)
end

# ---- trim ----

"""
    f16_trim(env = Environment(); lat = 0, lon = 0, alt, v_ned, veh = F16(), lateral = false)
    f16_trim(env; lat, lon, alt, speed, course, ...)

Level trim at t = 0 (lat, lon, course in rad, alt in m, speeds in m/s), body rates zero relative to
NED. The default is NASA's method (README): wings level, no aileron or rudder, solving pitch,
elevator and throttle for zero along-track, vertical and pitch acceleration. `lateral = true` also
solves roll, aileron and rudder so that side, roll and yaw accelerations vanish too.

Returns a NamedTuple with `x0`, `u`, pitch, roll, alpha, beta (rad), elevator, aileron, rudder (deg),
throttle (pct), keas, and `accel`: (NED acceleration m/s^2..., body angular acceleration rad/s^2...).
"""
function f16_trim(env::Environment = Environment(); lat = 0.0, lon = 0.0, alt, v_ned = nothing,
                  speed = nothing, course = 0.0, veh::F16 = F16(), lateral = false,
                  tol = 1e-8, maxiter = 40)
    v = v_ned === nothing ? SVector(speed * cos(course), speed * sin(course), 0.0) : Vec3(v_ned)
    air = v - env.wind(alt, 0.0)
    heading = atan(air[2], air[1])
    state(z) = initial_state(env; lat, lon, alt, v_ned = v, euler = SVector(z[4], z[1], heading))
    control(z) = SVector(z[2], z[5], z[6], z[3])

    # NED acceleration and rate of the NED-relative body rate, by differencing along xdot
    function accel(z)
        x = state(z)
        xd = dynamics(veh, env, x, control(z), 0.0)
        h = 1e-3
        a = flight_condition(env, x + h * xd, h)
        b = flight_condition(env, x - h * xd, -h)
        vcat((a.v_ned - b.v_ned) / 2h, (a.omega_n - b.omega_n) / 2h)
    end

    free = lateral ? collect(1:6) : collect(1:3)   # pitch, elevator, throttle, roll, aileron, rudder
    function residual(z)
        a = accel(z)
        along = cos(heading) * a[1] + sin(heading) * a[2]
        side = -sin(heading) * a[1] + cos(heading) * a[2]
        all6 = (along, a[3], a[5], side, a[4], a[6])
        [all6[i] for i in free]
    end

    z = [0.05, -2.0, 20.0, 0.0, 0.0, 0.0]
    r = residual(z)
    iterations = 0
    while norm(r) > tol && iterations < maxiter
        iterations += 1
        jac = zeros(length(free), length(free))
        for (k, i) in enumerate(free)
            d = copy(z); d[i] += 1e-6
            jac[:, k] = (residual(d) - r) / 1e-6
        end
        step = jac \ r
        s = 1.0
        while true                             # halve the step until the residual drops
            new = copy(z)
            new[free] -= s * step
            rn = residual(new)
            if norm(rn) < norm(r) || s < 1e-3
                z, r = new, rn
                break
            end
            s /= 2
        end
    end
    norm(r) <= tol || error("f16_trim did not converge: residual $(norm(r)) after $iterations steps, z = $z")

    x0 = state(z)
    fc = flight_condition(env, x0, 0.0)
    (x0 = x0, u = control(z), roll = z[4], pitch = z[1], yaw = heading, alpha = fc.alpha, beta = fc.beta,
     elevator = z[2], aileron = z[5], rudder = z[6], throttle = z[3], keas = f16_keas(fc),
     lat = Float64(lat), lon = Float64(lon), alt = Float64(alt), v_ned = v,
     course_deg = atan(v[2], v[1]) / DEG, sensors = f16_sensors(fc), accel = accel(z),
     iterations = iterations)
end

# ---- controllers for simulate() ----

const Changes = Vector{Tuple{Float64,Symbol,Float64}}

# Value of a command at time t, after any changes due by then.
@inline function _command(changes::Changes, name::Symbol, initial::Float64, t)
    v = initial
    for (tc, n, value) in changes
        n === name && t >= tc - 1e-9 && (v = value)
    end
    v
end

function _check_changes(changes, names)
    c = sort!(Changes(changes); by = first)
    all(x -> x[2] in names, c) || throw(ArgumentError("command names are $names"))
    c
end

"""
    F16Autopilot(trim; keas = trim.keas, alt_ft, course_deg, lateral_offset_ft = 0, changes = [])

Controller for `simulate` built on F16_control.dml. `changes` is a list of (time_s, name, value)
with name one of :keas, :alt_ft, :course_deg, :lateral_offset_ft. Defaults hold the trim state.

The lateral offset is the wanted track, feet to the right of the line through the trim point on the
trim course. When it is used, the distance from that track is fed back as the lateral deviation;
otherwise the deviation is zero, as in NASA's heading case.
"""
struct F16Autopilot
    keas::Float64
    alt_ft::Float64
    course_deg::Float64
    offset_ft::Float64
    changes::Changes
    track::Bool
    lat0::Float64
    lon0::Float64
    course0::Float64     # rad
    throttle_trim::Float64
    stick_trim::Float64
end

function F16Autopilot(trim; keas = trim.keas, alt_ft = trim.alt / FT, course_deg = trim.course_deg,
                      lateral_offset_ft = 0.0, changes = Changes())
    c = _check_changes(changes, (:keas, :alt_ft, :course_deg, :lateral_offset_ft))
    track = lateral_offset_ft != 0 || any(x -> x[2] === :lateral_offset_ft, c)
    F16Autopilot(keas, alt_ft, course_deg, lateral_offset_ft, c, track, trim.lat, trim.lon,
                 trim.course_deg * DEG, f16_control_trim(trim)...)
end

# Feet right of the constant-course line from (lat0, lon0), flat over the mid latitude.
@inline function _cross_track_ft(lat0, lon0, course, lat, lon)
    mid = (lat + lat0) / 2
    d = sqrt(1 - WGS84.e2 * sin(mid)^2)
    north = (lat - lat0) * WGS84.a * (1 - WGS84.e2) / d^3
    east = rem(lon - lon0, 2pi, RoundNearest) * WGS84.a / d * cos(mid)
    (-sin(course) * north + cos(course) * east) / FT
end

@inline function (ap::F16Autopilot)(t, x, fc::FlightCondition)
    latdev = ap.track ? _cross_track_ft(ap.lat0, ap.lon0, ap.course0, fc.lat, fc.lon) -
                        _command(ap.changes, :lateral_offset_ft, ap.offset_ft, t) : 0.0
    SVector(f16_flight_computer(f16_sensors(fc)...,
                                _command(ap.changes, :keas, ap.keas, t),
                                _command(ap.changes, :alt_ft, ap.alt_ft, t),
                                _command(ap.changes, :course_deg, ap.course_deg, t),
                                latdev, ap.throttle_trim, ap.stick_trim))
end

"""
    F16Circumnavigator(trim; pole, keas = trim.keas, alt_ft, changes = [])

Controller for `simulate` built on F16_gnc.dml: a 3 nmi counterclockwise circle about the North Pole
(`pole = true`) or the equator / date line point. `changes` as in `F16Autopilot` (:keas, :alt_ft).
"""
struct F16Circumnavigator
    pole::Float64
    keas::Float64
    alt_ft::Float64
    changes::Changes
    throttle_trim::Float64
    stick_trim::Float64
end

F16Circumnavigator(trim; pole::Bool, keas = trim.keas, alt_ft = trim.alt / FT, changes = Changes()) =
    F16Circumnavigator(pole, keas, alt_ft, _check_changes(changes, (:keas, :alt_ft)),
                       f16_control_trim(trim)...)

@inline (g::F16Circumnavigator)(t, x, fc::FlightCondition) =
    SVector(f16_guidance(f16_sensors(fc)..., fc.lat / DEG, fc.lon / DEG, g.pole,
                         _command(g.changes, :keas, g.keas, t), _command(g.changes, :alt_ft, g.alt_ft, t),
                         g.throttle_trim, g.stick_trim))
