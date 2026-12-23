# NASA F-16 check cases 11 to 13.4, 15 and 16.
# Yardstick: the difference between NASA sims 4 and 5, which fly the same wings level trim and the
# same commands. Sim 2 banks in trim and flies a different speed step in 13.2, so the spread of all
# three is very wide. Ours must be no further from sim 4 or 5 than they are from each other.
# Known to be outside that (marked broken): attitude in 13.3 and 13.4, and altitude, position,
# velocity and attitude in 15. Case 15 altitude is also outside the spread of all three sims.
using Test, Hifi6DOF

const F16_IDS = (11, 12, 13.1, 13.2, 13.3, 13.4, 15, 16)
const F16_KEYS = ("altitudeMsl_ft", "position_ft", "velocity_ft_s", "attitude_deg")
const F16_OUTSIDE = Dict(13.3 => ("attitude_deg",), 13.4 => ("attitude_deg",), 15 => F16_KEYS)

f16_runs = Dict{Float64,Any}()
let lock = ReentrantLock()
    Threads.@threads :dynamic for n in collect(F16_IDS)
        case = atmos_case(n)
        refs = load_references(case)
        traj = run_case(case)
        d = Dict(r.sim => compare(traj, r) for r in refs)
        out = (; case, refs, d, w45 = compare(refs[2], refs[3]), wide = spread(refs))
        Base.@lock lock f16_runs[n] = out
    end
end

@testset "NASA F-16 case $n" for n in F16_IDS
    r = f16_runs[n]
    @test [x.sim for x in r.refs] == [2, 4, 5]
    for k in F16_KEYS
        closest = min(r.d[4][k], r.d[5][k])
        if k in get(F16_OUTSIDE, n, ())
            @test_broken closest <= r.w45[k]
        else
            @test closest <= r.w45[k]
        end
        # every case except 15 altitude is inside the spread of all three
        if (n, k) == (15, "altitudeMsl_ft")
            @test_broken minimum(d[k] for d in values(r.d)) <= r.wide[k]
        else
            @test minimum(d[k] for d in values(r.d)) <= r.wide[k]
        end
    end
end

# Guards on the known gaps, as multiples of the sim 4 to 5 difference (measured 1.4, 1.5 and up to 5.2).
@testset "known gaps do not grow" begin
    for (n, limit) in ((13.3, 2.0), (13.4, 2.0), (15, 6.0)), k in F16_OUTSIDE[n]
        r = f16_runs[n]
        @test min(r.d[4][k], r.d[5][k]) <= limit * r.w45[k]
    end
end

# Open loop (11, 12) and the equator circle (16) have a near twin in sim 5. Regression bounds, each
# well under a tenth of the sim 4 to 5 difference in position (4, 7.5 and 17 ft).
@testset "twin of sim 5" begin
    for (n, ft, deg) in ((11, 0.05, 1e-4), (12, 0.05, 1e-4), (16, 1.0, 0.05))
        @test f16_runs[n].d[5]["position_ft"] < ft
        @test f16_runs[n].d[5]["attitude_deg"] < deg
    end
end

# The explanations in scripts/checkcases.jl: with the option, the gap to sim 5 falls inside the
# sim 4 to 5 difference.
@testset "explanations" begin
    for (n, options) in ((13.3, (; continuous = true)), (13.4, (; continuous = true)),
                         (15, (; sensor_rates = :ecef)))
        r = f16_runs[n]
        d = compare(run_case(r.case; options...), r.refs[3])
        for k in ("position_ft", "velocity_ft_s", "attitude_deg")
            @test d[k] <= r.w45[k]
        end
    end
end

@testset "case list and position across the date line" begin
    @test length(atmos_cases()) == 18
    @test_throws ArgumentError atmos_case(14)
    a = geodetic_to_ecef(WGS84, 0.0, deg2rad(179.9999), 0.0)
    b = geodetic_to_ecef(WGS84, 0.0, deg2rad(-179.9999), 0.0)
    @test sqrt(sum(abs2, a - b)) < 23                   # 0.0002 deg of longitude, not 360
end
