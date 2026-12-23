# Nominal Prometheus flight against its telemetry, plus a sensitivity table.
# julia --project=. scripts/prometheus.jl     (writes out/prometheus.csv)
using Hifi6DOF
using Printf, Statistics

const ROOT = dirname(@__DIR__)
const G0 = 9.80665

# Telemetry columns by name. "altitude" appears twice: first barometric, then GPS.
function telemetry(file)
    lines = readlines(joinpath(ROOT, "data", "prometheus", file))
    head = strip.(split(lines[1], ','))
    rows = [strip.(split(l, ',')) for l in lines[2:end]]
    col(i) = [something(tryparse(Float64, r[i]), NaN) for r in rows]
    at(n) = col(findfirst(==(n), head))
    (t = at("time"), height = at("height"), speed = at("speed"), accel = at("acceleration"),
     pressure = at("pressure"), baro = at("altitude"), gps = col(findlast(==("altitude"), head)))
end

# Keep the first row of each time stamp (records repeat) and only finite values
function series(t, y)
    keep = [i for i in eachindex(t) if isfinite(y[i]) && (i == 1 || t[i] != t[i-1])]
    (t[keep], y[keep])
end

interp(t, y, s) = (i = searchsortedlast(t, s); i < 1 ? y[1] : i >= length(t) ? y[end] :
                   y[i] + (y[i+1] - y[i]) * (s - t[i]) / (t[i+1] - t[i]))
rms(e) = sqrt(mean(abs2, e))

# Running median over 21 samples. It removes the pressure spike from the drogue charge at apogee
# (TeleMetrum drops 600 m for one sample, then rebounds), and is applied to both computers.
medfilt(y, n = 10) = [median(view(y, max(1, i - n):min(length(y), i + n))) for i in eachindex(y)]

function measured(file)
    d = telemetry(file)
    th, hraw = series(d.t, d.height)
    h = medfilt(hraw)
    up = findall(s -> 0 <= s <= 40, th)
    i = up[argmax(h[up])]
    t_apo = th[i]
    # GPS: height above that unit's own pad fix; keep only samples where a new fix arrived
    tg, g = series(d.t, d.gps)
    g0 = mean(g[tg .< 0])
    fresh = [k for k in 2:length(g) if g[k] != g[k-1] && 0 <= tg[k] <= 40]
    j = fresh[argmax(g[fresh])]
    ta, a = series(d.t, d.accel)
    boost = findall(s -> 0 <= s <= 4.9, ta)
    a_avg = maximum(mean(a[(ta .>= s) .& (ta .<= s + 0.1)]) for s in ta[boost])
    ts, v = series(d.t, d.speed)
    bs = findall(s -> 0 <= s <= 6, ts)
    has_speed = count(s -> 1 <= s <= 4.5, ts) > 50      # TeleMega logs no speed in boost
    gap = maximum(diff(filter(s -> 0 <= s <= t_apo, th)))
    jump = maximum(abs.(diff(hraw[up])))
    raw_apogee = maximum(hraw[up])
    sp_t = filter(x -> 0 <= x <= 10, ts)        # height from the logged speed, to 10 s
    sp_v = [interp(ts, v, x) for x in sp_t]
    sp_h = cumsum(vcat(0.0, [(sp_v[k] + sp_v[k-1]) / 2 * (sp_t[k] - sp_t[k-1]) for k in 2:length(sp_t)]))
    (; sp_t, sp_h, th, h, t_apo, apogee = h[i], tg = tg[fresh], g = g[fresh] .- g0, gps_apogee = g[j] - g0,
     gps_t = tg[j], raw_apogee, max_speed = has_speed ? maximum(v[bs]) : NaN,
     burnout_speed = has_speed ? interp(ts, v, 4.897) : NaN, a_raw = maximum(a[boost]), a_avg,
     gap, jump)
end

# Simulated heights on a fine time grid, true and as a barometric altimeter would read them
function run_sim(; kw...)
    p = prometheus(; kw...)
    r = rocket_trajectory(p)
    l = p.launch
    h = [f.alt - l.alt for f in r.fc]
    p0 = rocket_air(p.vehicle, l.alt).p
    baro = [baro_height(rocket_air(p.vehicle, f.alt).p) - baro_height(p0) for f in r.fc]
    (; p, r, t = vcat(0.0, r.t), h = vcat(0.0, h), baro = vcat(0.0, baro))
end

function ascent_error(m, t, h, mt, mh)
    k = findall(s -> 0 <= s <= m.t_apo, mt)
    rms([interp(t, h, mt[i]) - mh[i] for i in k])
end

function main()
    units = ["TeleMetrum 5115" => measured("2022-06-24-serial-5115-flight-0001-TeleMetrum.csv"),
             "TeleMega 6583" => measured("2022-06-24-serial-6583-flight-0003-TeleMega.csv")]
    s = run_sim()
    std = run_sim(atmosphere = :us76)
    a, b = s.r.summary, std.r.summary

    @printf("\nRail exit %.3f s at %.2f m/s (RocketPy 0.385 s, 25.26 m/s). Max Mach %.3f.\n",
            a.t_exit, a.exit_speed, a.max_mach)
    println("\n                                   Simulated              Measured")
    println("                              logged day   US 1976   Metrum     Mega")
    row(name, x, y, m1, m2) = @printf("%-28s %9.1f %9.1f %9.1f %9.1f\n", name, x, y, m1, m2)
    m1, m2 = units[1].second, units[2].second
    row("Apogee, GPS (m)", a.apogee, b.apogee, m1.gps_apogee, m2.gps_apogee)
    row("Apogee, baro (m)", maximum(s.baro), maximum(std.baro), m1.apogee, m2.apogee)
    row("Time of apogee, baro (s)", a.t_apogee, b.t_apogee, m1.t_apo, m2.t_apo)
    row("Time of apogee, GPS (s)", a.t_apogee, b.t_apogee, m1.gps_t, m2.gps_t)
    row("Max speed (m/s)", a.max_speed, b.max_speed, m1.max_speed, m2.max_speed)
    row("Burnout speed (m/s)", a.burnout_speed, b.burnout_speed, m1.burnout_speed, m2.burnout_speed)
    row("Max accel, 0.1 s mean", a.max_accel, b.max_accel, m1.a_avg, m2.a_avg)
    @printf("Unfiltered extremes: baro apogee %.1f and %.1f m, acceleration %.1f and %.1f m/s^2 (launch transient).\n",
            m1.raw_apogee, m2.raw_apogee, m1.a_raw, m2.a_raw)

    println("\nApogee error, simulated minus measured")
    for (name, m) in units
        for (label, x) in (("logged day", s), ("US 1976", std))
            g = x.r.summary.apogee - m.gps_apogee
            br = maximum(x.baro) - m.apogee
            @printf("  %-16s %-11s GPS %+6.0f m (%+5.1f%%)   baro %+6.0f m (%+5.1f%%)\n", name, label,
                    g, 100g / m.gps_apogee, br, 100br / m.apogee)
        end
    end

    println("\nRMS altitude error over ascent (m)    logged day   US 1976")
    for (name, m) in units
        @printf("  %-16s baro against sim baro %9.1f %9.1f\n", name,
                ascent_error(m, s.t, s.baro, m.th, m.h), ascent_error(m, std.t, std.baro, m.th, m.h))
        @printf("  %-16s GPS against sim true  %9.1f %9.1f\n", name,
                ascent_error(m, s.t, s.h, m.tg, m.g), ascent_error(m, std.t, std.h, m.tg, m.g))
        @printf("  %-16s largest time gap %.2f s, largest raw height step %.1f m\n", name, m.gap, m.jump)
    end
    println("\nWhich sensor is off early in the flight? Heights above the pad, m (vertical ~ 0.98 of path)")
    println("   t_s   sim true   integral of logged speed   sim as baro   baro Metrum   baro Mega")
    for t in (3.0, 4.9, 7.0, 10.0)
        @printf("  %4.1f %9.0f %20.0f %18.0f %12.0f %11.0f\n", t, interp(s.t, s.h, t),
                interp(m1.sp_t, m1.sp_h, t), interp(s.t, s.baro, t), interp(m1.th, m1.h, t), interp(m2.th, m2.h, t))
    end
    for (name, m) in units     # diagnostic only, not applied to any number above
        best = argmin(l -> ascent_error(m, s.t, s.h, m.tg .- l, m.g), 0.0:0.05:2.0)
        @printf("  %-16s GPS fits the sim best if %.2f s late: RMS %.0f m\n", name, best,
                ascent_error(m, s.t, s.h, m.tg .- best, m.g))
    end

    println("\nRocketPy: 4189 m simulated, 3904 m measured (baro, TeleMetrum, unfiltered), 7.3% high.")
    @printf("Against GPS (%.0f m) RocketPy's 4189 m is %+.1f%%.\n", m1.gps_apogee,
            100 * (4188.81 - m1.gps_apogee) / m1.gps_apogee)

    println("\nSensitivity of apogee (m above pad, change from nominal). Not used to tune anything.")
    cases = ["nominal (logged day)" => (;), "US 1976 air" => (atmosphere = :us76,),
             "pad air 296 K, from GPS/baro" => (dT = 296.0 - 306.85,),
             "drag -10%" => (drag = 0.9,), "drag +10%" => (drag = 1.1,),
             "airframe mass -2%" => (mass = 0.98,), "airframe mass +2%" => (mass = 1.02,),
             "thrust -3%" => (thrust = 0.97,), "thrust +3%" => (thrust = 1.03,),
             "density -5%" => (density = 0.95,), "density +5%" => (density = 1.05,),
             "normal force -20%" => (cna = 0.8,), "normal force +20%" => (cna = 1.2,),
             "inclination -2 deg" => (d_inclination = -2DEG,), "inclination +2 deg" => (d_inclination = 2DEG,),
             "wind 5 m/s head (from 75)" => (wind_speed = 5.0, wind_from = 75DEG),
             "wind 5 m/s tail (from 255)" => (wind_speed = 5.0, wind_from = 255DEG),
             "wind 5 m/s cross (from 165)" => (wind_speed = 5.0, wind_from = 165DEG),
             "thrust misaligned 0.2 deg" => (thrust_pitch = 0.2DEG,)]
    base = a.apogee
    for (name, kw) in cases
        h = fly_rocket(prometheus(; kw...)).apogee
        @printf("  %-30s %7.0f %+7.0f\n", name, h, h - base)
    end

    mkpath(joinpath(ROOT, "out"))
    open(joinpath(ROOT, "out", "prometheus.csv"), "w") do io
        println(io, "t_s,height_m,sim_baro_height_m,speed_mps,mach,alpha_deg,lat_deg,lon_deg,us76_height_m,metrum_baro_height_m,mega_baro_height_m")
        l = s.p.launch
        for (i, f) in enumerate(s.r.fc)
            t = s.r.t[i]
            @printf(io, "%.3f,%.2f,%.2f,%.2f,%.4f,%.3f,%.7f,%.7f,%.2f,%.2f,%.2f\n", t, f.alt - l.alt,
                    s.baro[i+1], sqrt(sum(abs2, f.v_ned)), f.V / rocket_air(s.p.vehicle, f.alt).a,
                    acos(clamp(cos(f.alpha) * cos(f.beta), -1, 1)) / DEG, f.lat / DEG, f.lon / DEG,
                    interp(std.t, std.h, t), interp(m1.th, m1.h, t), interp(m2.th, m2.h, t))
        end
    end
    println("\nWrote out/prometheus.csv")
end

main()
