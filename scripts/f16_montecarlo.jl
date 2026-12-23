# Monte Carlo of the F-16 autopilot flying NASA case 13.1: +100 ft altitude step at t = 5 s, with an
# aircraft that is not quite the one the autopilot was designed for.
# julia -t auto --project=. scripts/f16_montecarlo.jl [runs]
#
# The spreads are assumptions chosen to exercise the simulator. They are not F-16 program data.
using Hifi6DOF, LinearAlgebra, Printf, Random, StaticArrays

const N = isempty(ARGS) ? 10_000 : parse(Int, ARGS[1])
const DT = 0.01
const T_END = 60.0

"The F-16 with scaled aero and engine force and moment."
struct OffNominalF16 <: Vehicle
    f16::F16
    kF::Float64
    kM::Float64
end
Hifi6DOF.massprops(v::OffNominalF16, t) = massprops(v.f16, t)
@inline function Hifi6DOF.loads(v::OffNominalF16, u, fc::FlightCondition, t)
    F, M = loads(v.f16, u, fc, t)
    # scale the moment about the reference center, then move it back to the center of mass
    r = v.f16.r_cm
    (v.kF * F, v.kM * (M + cross(r, F)) - v.kF * cross(r, F))
end

struct ConstantWind; w::SVector{3,Float64}; end
@inline (c::ConstantWind)(alt, t) = c.w

"Standard day pressure with the temperature shifted by dT."
struct ShiftedDay; dT::Float64; end
@inline function (d::ShiftedDay)(alt, t)
    s = atmosphere(alt); T = s.T + d.dT
    AirState(T, s.p, s.rho * s.T / T, s.a * sqrt(T / s.T))
end

const SITE = (lat = 36.01916667DEG, lon = -75.67444444DEG, alt = 10013FT)
const V0 = SVector(400.0, 400.0, 0.0) * FT
const TRIM = f16_trim(Environment(); SITE..., v_ned = V0)     # the flight computer always uses these
const AP = F16Autopilot(TRIM; changes = [(5.0, :alt_ft, 10113.0)])

function fly(veh, env)
    wind = env.wind(SITE.alt, 0.0)      # start at the design airspeed whatever the wind
    x = initial_state(env; SITE..., v_ned = V0 + wind, euler = SVector(0.0, TRIM.pitch, TRIM.yaw))
    peak = 0.0; droll = 0.0; dpitch = 0.0; err = NaN; dv = NaN; t = 0.0
    for k in 1:round(Int, T_END / DT)
        fc = flight_condition(env, x, t)
        x = step_rk4(veh, env, x, AP(t, x, fc), t, DT)
        t = k * DT
        h = fc.alt / FT - 10113
        peak = max(peak, h)
        droll = max(droll, abs(fc.euler[1]) / DEG)
        dpitch = max(dpitch, abs(fc.euler[2] - TRIM.pitch) / DEG)
        err = h; dv = f16_keas(fc) - TRIM.keas
        # out of control: more than 1000 ft off, or past 60 deg in roll or pitch, or no longer finite
        (abs(h) < 1000 && droll < 60 && dpitch < 60) || return (lost = true, peak, err, dv, dpitch)
    end
    (lost = false, peak, err, dv, dpitch)
end

function plant(; cg = 25.0, mass = 1.0, inertia = 1.0, kF = 1.0, kM = 1.0)
    f = F16(; cg)
    OffNominalF16(F16(MassProps(f.mp.m * mass, f.mp.J * inertia), f.r_cm, f.S, f.b, f.c), kF, kM)
end

function one_flight(rng, i)
    veh = plant(cg = 25 + 1.5randn(rng), mass = 1 + 0.03randn(rng), inertia = 1 + 0.05randn(rng),
                kF = 1 + 0.03randn(rng), kM = 1 + 0.05randn(rng))
    a = 2pi * rand(rng); w = abs(8randn(rng))
    env = Environment(WGS84; wind = ConstantWind(SVector(w * cos(a), w * sin(a), 0.0)),
                      atmosphere = ShiftedDay(10randn(rng)))
    fly(veh, env)
end

function main()
    monte_carlo(one_flight, 2)
    nominal = fly(plant(), Environment(WGS84; wind = ConstantWind(zeros(SVector{3})), atmosphere = ShiftedDay(0.0)))
    @printf("Nominal: peak %+.1f ft and %+.1f ft at 60 s from the new altitude\n\n", nominal.peak, nominal.err)

    println("| Threads | Flights per second | Speedup | Times faster than real time |\n|---|---|---|---|")
    base = 0.0
    for k in unique(filter(<=(Threads.nthreads()), [1, 2, 4, 8, Threads.nthreads()]))
        rate = maximum(80k / @elapsed(monte_carlo(one_flight, 80k; ntasks = k)) for _ in 1:3)
        k == 1 && (base = rate)
        @printf("| %d | %.0f | %.1f | %.0f |\n", k, rate, rate / base, rate * T_END)
    end

    t = @elapsed runs = monte_carlo(one_flight, N; seed = 131)
    ok = filter(r -> !r.lost, runs)
    @printf("\n%d flights of %.0f s in %.1f s on %d threads. Lost control: %d\n\n", N, T_END, t,
            Threads.nthreads(), N - length(ok))
    println("| Of the flights that stayed in control | Mean | Std | 5% | 95% |\n|---|---|---|---|---|")
    for (name, key) in (("Overshoot past the new altitude, ft", :peak), ("Altitude error at 60 s, ft", :err),
                        ("Airspeed error at 60 s, KEAS", :dv), ("Largest pitch change, deg", :dpitch))
        s = summarize([getfield(r, key) for r in ok])
        @printf("| %s | %.2f | %.2f | %.2f | %.2f |\n", name, s.mean, s.std, s.p05, s.p95)
    end

    println("\nCenter of mass sweep, everything else nominal:")
    calm = Environment(WGS84; wind = ConstantWind(zeros(SVector{3})), atmosphere = ShiftedDay(0.0))
    for cg in 21:2:45
        r = fly(plant(; cg), calm)
        println("  ", cg, "% chord: ", r.lost ? "lost control" : @sprintf("%+.1f ft at 60 s, pitch change %.1f deg", r.err, r.dpitch))
    end
end
main()
