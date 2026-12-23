using Test, Hifi6DOF, StaticArrays, DelimitedFiles

const F16_CASES = joinpath(@__DIR__, "..", "data", "nasa", "cases", "Atmospheric_checkcases")

# columns of one NASA sim, at its own times
function nasa_sim(case, sim)
    dir = only(filter(x -> startswith(x, "Atmos_$(case)_"), readdir(F16_CASES)))
    data, head = readdlm(joinpath(F16_CASES, dir, "Atmos_$(case)_sim_$sim.csv"), ',', Float64; header = true)
    d = Dict{String,Vector{Float64}}()
    for (i, h) in enumerate(vec(head))
        get!(d, String(strip(h)), data[:, i])
    end
    d
end

const F16_COLUMNS = ["altitudeMsl_ft", "latitude_deg", "longitude_deg",
    "feVelocity_ft_s_X", "feVelocity_ft_s_Y", "feVelocity_ft_s_Z",
    "eulerAngle_deg_Roll", "eulerAngle_deg_Pitch", "eulerAngle_deg_Yaw",
    "bodyAngularRateWrtEi_deg_s_Roll", "bodyAngularRateWrtEi_deg_s_Pitch",
    "bodyAngularRateWrtEi_deg_s_Yaw"]

# the same columns from a trajectory saved every 0.1 s
function as_columns(tr)
    vals = [(fc.alt / FT, fc.lat / DEG, fc.lon / DEG, (fc.v_ned ./ FT)..., (fc.euler ./ DEG)...,
             (fc.omega_i ./ DEG)...) for fc in tr.fc]
    d = Dict(k => [v[i] for v in vals] for (i, k) in enumerate(F16_COLUMNS))
    d["time"] = tr.t
    d
end

# largest difference over the times both have
function largest(a, b, k)
    ib = Dict(round(Int, 10t) => i for (i, t) in enumerate(b["time"]))
    maximum(abs(a[k][i] - b[k][ib[round(Int, 10t)]])
            for (i, t) in enumerate(a["time"]) if haskey(ib, round(Int, 10t)))
end

case_trim(env, alt_ft, v_ft_s; kw...) =
    f16_trim(env; lat = 36.01916667DEG, lon = -75.67444444DEG, alt = alt_ft * FT,
             v_ned = SVector(v_ft_s, v_ft_s, 0.0) * FT, kw...)

step_allocs(veh, env, x, u) = (step_rk4(veh, env, x, u, 0.0, 0.01); @allocated step_rk4(veh, env, x, u, 0.0, 0.01))
ctl_allocs(c::C, x, fc) where {C} = (c(6.0, x, fc); @allocated c(6.0, x, fc))

@testset "F-16" begin
    env = Environment()
    veh = F16()
    @test veh.mp.m ≈ 637.1595 * SLUG
    @test veh.mp.J[1,3] ≈ -982 * SLUGFT2
    @test veh.r_cm[1] ≈ 1.132 * FT

    trim = case_trim(env, 10013.0, 400.0)
    full = case_trim(env, 10013.0, 400.0; lateral = true)

    @testset "trim" begin
        a = trim.accel
        @test abs(a[1] + a[2]) / sqrt(2) < 1e-8          # along the track (heading 45 deg)
        @test abs(a[3]) < 1e-8 && abs(a[5]) < 1e-8
        @test maximum(abs, full.accel) < 1e-8
        # README: 2.6538 deg, -3.2410 deg, 13.9019 pct, with constant gravity
        @test trim.pitch / DEG ≈ 2.6538 atol = 0.03
        @test trim.elevator ≈ -3.2410 atol = 0.02
        @test trim.throttle ≈ 13.9019 atol = 0.05
        @test trim.roll == 0 && trim.aileron == 0 && trim.rudder == 0
        @test -0.2 < full.roll / DEG < -0.05             # Coriolis needs a little bank
    end

    @testset "no allocation" begin
        @test step_allocs(veh, env, trim.x0, trim.u) == 0
        fc = flight_condition(env, trim.x0, 0.0)
        @test ctl_allocs(F16Autopilot(trim; changes = [(5.0, :lateral_offset_ft, 2000.0)]), trim.x0, fc) == 0
        @test ctl_allocs(F16Circumnavigator(trim; pole = true), trim.x0, fc) == 0
    end

    @testset "autopilot holds trim" begin
        fc = flight_condition(env, trim.x0, 0.0)
        ap = F16Autopilot(trim)
        u = ap(0.0, trim.x0, fc)
        # Level flight turns with the round Earth at v/R, about 3e-5 rad/s. The law sees that rate, so
        # its answer is a few 1e-4 deg from trim, not exactly on it.
        @test u ≈ trim.u atol = 1e-3
        flat = f16_flight_computer(f16_sensors(fc)..., ap.keas, ap.alt_ft, ap.course_deg, 0.0,
                                   ap.throttle_trim, ap.stick_trim)
        @test SVector(flat) == u
    end

    # Open loop: NASA's sims 4 and 5 use the same wings level trim. Sim 2 banks and drifts apart
    # from both, so the bound is twice what 4 and 5 differ from each other.
    @testset "case $case" for (case, alt, v) in (("11", 10013.0, 400.0), ("12", 30013.0, 1414.213562))
        t = case_trim(env, alt, v)
        mine = as_columns(simulate(veh, env, t.x0; dt = 0.01, tf = 180.0, save_every = 10,
                                   controller = (a, b, c) -> t.u))
        s4, s5 = nasa_sim(case, "04"), nasa_sim(case, "05")
        for k in F16_COLUMNS
            bound = 2 * largest(s4, s5, k)
            @test largest(mine, s4, k) <= bound
            @test largest(mine, s5, k) <= bound
        end
    end

    # Altitude step: the three sims differ in the fast pitch transient, so each column must stay
    # within 1.2 times the widest pair of NASA sims, against every sim.
    @testset "case 13.1" begin
        ap = F16Autopilot(trim; changes = [(5.0, :alt_ft, 10113.0)])
        mine = as_columns(simulate(veh, env, trim.x0; dt = 0.01, tf = 60.0, save_every = 10, controller = ap))
        sims = [nasa_sim("13p1", s) for s in ("02", "04", "05")]
        for k in F16_COLUMNS
            spread = maximum(largest(sims[i], sims[j], k) for (i, j) in ((1, 2), (1, 3), (2, 3)))
            @test all(largest(mine, s, k) <= 1.2 * spread for s in sims)
        end
        @test mine["altitudeMsl_ft"][end] ≈ 10113 atol = 0.5
    end

    @testset "other commands" begin
        run(ap, tf) = simulate(veh, env, trim.x0; dt = 0.01, tf, controller = ap, save_every = 100)
        tr = run(F16Autopilot(trim; changes = [(5.0, :keas, trim.keas - 10)]), 60.0)
        @test f16_keas(tr.fc[end]) ≈ trim.keas - 10 atol = 1.0
        tr = run(F16Autopilot(trim; changes = [(5.0, :course_deg, 60.0)]), 30.0)
        @test tr.fc[end].euler[3] / DEG ≈ 60 atol = 1.0
        tr = run(F16Autopilot(trim; changes = [(5.0, :lateral_offset_ft, 2000.0)]), 90.0)
        right = Hifi6DOF._cross_track_ft(trim.lat, trim.lon, 45DEG, tr.fc[end].lat, tr.fc[end].lon)
        @test right ≈ 2000 atol = 50
        @test_throws ArgumentError F16Autopilot(trim; changes = [(1.0, :altitude, 0.0)])
        # equator / date line circle: settles 3 nmi out
        t = f16_trim(env; lat = 0.0, lon = -179.95DEG, alt = 10013FT, speed = 565.6854FT, course = 45DEG)
        tr = simulate(veh, env, t.x0; dt = 0.01, tf = 360.0, save_every = 100,
                      controller = F16Circumnavigator(t; pole = false))
        fc = tr.fc[end]
        r = hypot(fc.lat / DEG, rem(fc.lon / DEG - 180, 360, RoundNearest)) * 60
        @test r ≈ 3 atol = 0.3
    end
end
