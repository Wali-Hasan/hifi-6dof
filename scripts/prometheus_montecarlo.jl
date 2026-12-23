# Monte Carlo of the Prometheus flight: where does the real apogee fall in the predicted spread?
# julia -t auto --project=. scripts/prometheus_montecarlo.jl [runs]
#
# The spreads below are assumptions, not team data. They were set once, before the first Monte Carlo
# run and after the nominal flight had been compared with GPS. Air temperature runs from the standard day to the reading of the sensor on the board.
using Hifi6DOF, Printf, Random

const N = isempty(ARGS) ? 20_000 : parse(Int, ARGS[1])
const GPS_APOGEE = (4133.0, 4130.0)     # TeleMetrum, TeleMega, m above the pad

function one_flight(rng, i; dT = nothing)
    p = prometheus(drag = 1 + 0.05randn(rng), thrust = 1 + 0.02randn(rng), mass = 1 + 0.01randn(rng),
                   cna = 1 + 0.10randn(rng), wind_speed = abs(3randn(rng)), wind_from = 2pi * rand(rng),
                   d_inclination = 1DEG * randn(rng), d_heading = 2DEG * randn(rng), dT = (draw = -28rand(rng); dT === nothing ? draw : dT))
    r = fly_rocket(p; dt = 0.02)
    (apogee = r.apogee, t_apogee = r.t_apogee, max_mach = r.max_mach)
end

function main()
    monte_carlo(one_flight, 100)        # compile
    println("| Threads | Flights per second | Speedup |\n|---|---|---|")
    base = 0.0
    for k in unique(filter(<=(Threads.nthreads()), [1, 2, 4, 8, Threads.nthreads()]))
        n = 2000k
        rate = maximum(n / @elapsed(monte_carlo(one_flight, n; ntasks = k)) for _ in 1:3)
        k == 1 && (base = rate)
        @printf("| %d | %.0f | %.1f |\n", k, rate, rate / base)
    end
    t = @elapsed runs = monte_carlo(one_flight, N; seed = 2022)
    a = [r.apogee for r in runs]
    s = summarize(a)
    @printf("\n%d flights in %.1f s on %d threads\n", N, t, Threads.nthreads())
    @printf("Apogee: mean %.0f m, std %.0f m, 5 to 95 percent %.0f to %.0f m\n", s.mean, s.std, s.p05, s.p95)
    mkpath("out"); write("out/prometheus_mc.csv", "apogee_m\n" * join(round.(a; digits = 1), "\n") * "\n")
    for g in GPS_APOGEE
        @printf("Measured %.0f m (GPS): percentile %.0f\n", g, percentile_of(a, g))
    end
    println("\nThat percentile depends on the air temperature, which nobody measured away from the board:")
    for (name, dT) in (("board sensor, 33.7 C", 0.0), ("RocketPy's 27 C", -6.85), ("standard day, 5.9 C", -27.8))
        v = [r.apogee for r in monte_carlo((g, i) -> one_flight(g, i; dT), N; seed = 2022)]
        @printf("  %-22s mean %.0f m, measured at percentile %.0f\n", name, summarize(v).mean, percentile_of(v, GPS_APOGEE[1]))
    end
end
main()
