# Software in the loop on NASA case 13.1. Starts scripts/flight_computer.jl as a child process and
# prints Markdown tables.
#   julia --project=. scripts/sitl.jl [--rate 100] [--duration 20]
# --rate and --duration set the first real-time run. Run it on a quiet machine for timing.
using Hifi6DOF, Printf
using Hifi6DOF: FT

option(name, default) = (i = findfirst(==(name), ARGS); i === nothing ? default : parse(Float64, ARGS[i+1]))

altitude(tr) = [f.alt / FT for f in tr.fc]
identical(a, b) = a.x == b.x && a.u == b.u
row(cells...) = println("| ", join(cells, " | "), " |")
head(cells...) = (row(cells...); row(fill("---", length(cells))...))
ms(x) = @sprintf("%.3f", x)
spread3(v) = (s = timing_summary(v); "$(ms(s.median)) / $(ms(s.p99)) / $(ms(s.max))")

function lockstep(case, truth)
    println("\n## Lockstep, case 13.1, 60 s at 100 Hz\n")
    tr, st = with_flight_computer(link -> run_sitl(case; link))
    head("frames", "commands answered", "resent", "rejected", "bit for bit as in process", "final altitude ft", "wall s")
    row(st.frames, "$(st.answered) of $(st.sent)", st.resent, Hifi6DOF.total(st.rejects), identical(tr, truth),
        @sprintf("%.3f", altitude(tr)[end]), @sprintf("%.2f", st.wall_s))
end

function realtime(case, truth, rate, duration)
    println("\n## Real time\n")
    println("Times in ms as median / p99 / max. Sim work does not include the flight computer. Jitter is how late each frame edge was released.")
    println("Garbage is collected once before the clock starts.\n")
    head("Hz", "s", "frames", "missed", "late", "unanswered", "overruns", "sim work per frame", "jitter",
         "GC pauses", "GC ms", "wall s", "max altitude difference from in process ft")
    for (hz, secs) in ((rate, duration), (500.0, duration), (1000.0, duration))
        tr, st = with_flight_computer(link -> run_sitl(case; link, mode = :realtime, rate = hz, duration = secs))
        ref = hz == 100 ? truth : run_sitl(case; rate = hz, duration = secs)[1]
        n = length(tr.t)
        row(Int(hz), secs, st.frames, st.missed, st.late, st.unanswered, st.overruns,
            spread3(st.compute_ms), spread3(st.jitter_ms), st.gc_pauses, ms(st.gc_ms),
            @sprintf("%.2f", st.wall_s), @sprintf("%.2g", maximum(abs.(altitude(tr) .- altitude(ref)[1:n]))))
    end
end

function latency(case)
    println("\n## Sensor latency at 100 Hz (60 s runs, delay simulated in process)\n")
    println("Limits (fixed before the sweep): alpha and beta inside the aero tables, altitude in 9,913")
    println("to 10,213 ft, and over the last 10 s within 2 ft of 10,113 with pitch rate under 0.5 deg/s.")
    println("Clean (added after review) also asks for under 1 deg of elevator swing in the last 10 s.\n")
    rows = f16_latency_sweep(0:30; case)
    head("frames", "ms", "within limits", "clean", "last 10 s elevator swing deg", "peak ft", "lowest ft", "last 10 s error ft",
         "last 10 s pitch rate deg/s", "max alpha deg", "failed")
    for r in rows[1:13]
        row(r.latency, 10r.latency, r.ok ? "yes" : "no", r.clean ? "yes" : "no", @sprintf("%.2f", r.tail_elevator_swing_deg),
            @sprintf("%.1f", r.peak_ft), @sprintf("%.1f", r.min_ft),
            @sprintf("%.3g", r.tail_error_ft), @sprintf("%.3g", r.tail_q_deg_s),
            @sprintf("%.1f", r.max_alpha_deg), r.reason)
    end
    first_bad = findfirst(r -> !r.ok, rows)
    limit = rows[first_bad-1].latency
    println("\nLargest latency within limits, with every smaller one too: ", limit, " frames (", 10limit, " ms).")
    println("Passing latencies above that, up to 30: ", count(r -> r.ok, rows[first_bad:end]), ".")

    println("\n### The limit, through the real UDP path (lockstep)\n")
    head("frames", "within limits", "last 10 s error ft", "bit for bit as in process")
    with_flight_computer() do link
        for L in (limit, limit + 1)
            faults = SITLFaults(latency = L)
            a = run_sitl(case; faults)[1]
            b = run_sitl(case; link, faults)[1]
            r = f16_step_check(b)
            row(L, r.ok ? "yes" : "no", @sprintf("%.3g", r.tail_error_ft), identical(a, b))
        end
    end
end

function noise_and_loss(case)
    println("\n## Noise and packet loss (lockstep through UDP, seed 1, 60 s)\n")
    head("noise scale", "loss", "packets lost", "peak ft", "last 10 s error ft", "last 10 s pitch rate deg/s")
    with_flight_computer() do link
        for (noise, loss) in ((1.0, 0.0), (0.0, 0.1), (0.0, 0.5), (1.0, 0.1))
            tr, st = run_sitl(case; link, faults = SITLFaults(; noise, loss))
            r = f16_step_check(tr)
            row(noise, loss, st.injected_lost, @sprintf("%.1f", r.peak_ft), @sprintf("%.3g", r.tail_error_ft),
                @sprintf("%.3g", r.tail_q_deg_s))
        end
    end
end

function watchdog(case)
    println("\n## Watchdog: the flight computer process is killed at t = 2 s (real time, 100 Hz)\n")
    tr, st = with_flight_computer() do link
        run_sitl(case; link, mode = :realtime, duration = 4.0, watchdog = 0.25,
                 on_frame = k -> k == 200 && kill(link.proc, Base.SIGKILL))
    end
    head("killed at s", "watchdog s", "loss of command at s", "run ended at s", "command held")
    row(2.0, 0.25, @sprintf("%.2f", st.loss_of_command), tr.t[end], all(==(tr.u[end]), tr.u[end-100:end]))
end

function main()
    case = f16_case131()
    truth = run_sitl(case)[1]
    lockstep(case, truth)
    realtime(case, truth, option("--rate", 100.0), option("--duration", 20.0))
    latency(case)
    noise_and_loss(case)
    watchdog(case)
end

main()
