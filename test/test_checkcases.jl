# NASA atmospheric check cases 1 to 10.
# Bound per case and signal: our difference to the closest NASA sim is no larger than the typical
# (median) distance from one NASA sim to its closest neighbour. That is measured from NASA's data.
using Test, Hifi6DOF

const KEYS = ("altitudeMsl_ft", "position_ft", "velocity_ft_s", "attitude_deg", "rate_deg_s")
# Floors for signals where NASA's sims agree to round-off. Initial rates are printed to 9 decimals
# in deg/s, so differences near 1e-9 are the input, not the model.
const FLOOR = Dict("altitudeMsl_ft" => 1e-6, "position_ft" => 1e-6, "velocity_ft_s" => 1e-8,
                   "attitude_deg" => 1e-6, "rate_deg_s" => 1e-8)

@testset "NASA case $n" for n in 1:10
    case = atmos_case(n)
    refs = load_references(case)
    @test length(refs) >= 4
    traj = run_case(case)
    ours = nearest(traj, refs)
    typical = neighbour_spread(refs)
    for k in KEYS
        @test ours[k][1] <= max(typical[k], FLOOR[k])
    end
    # Sim 4 is the closest twin of this code. Regression bound, far inside NASA's spread (about 0.5 ft).
    d = compare(traj, only(filter(r -> r.sim == 4, refs)))
    if n != 3
        @test d["position_ft"] < 0.01
        @test d["attitude_deg"] < 1e-6
    end
end

@testset "case 3, the two damping conventions" begin
    for (rates, sim) in ((:local, 5), (:inertial, 4))
        case = atmos_case(3; rates = rates)
        d = compare(run_case(case), load_reference(case, sim))
        @test d["attitude_deg"] < 0.005      # sims 5 and 6 differ by 0.0054 deg from each other
        @test d["rate_deg_s"] < 0.0005       # the two groups differ by about 0.004 deg/s
    end
end

@testset "comparison helpers" begin
    @test Hifi6DOF.wrap180(359.0) ≈ -1.0
    @test Hifi6DOF.interp([0.0, 1.0], [179.0, -179.0], 0.5, true) ≈ 180.0
    @test Hifi6DOF.rotation_angle((0.0, 90.0, 0.0), (30.0, 90.0, 30.0)) < 1e-5   # gimbal lock
    @test Hifi6DOF.rotation_angle((0.0, 0.0, 179.0), (0.0, 0.0, -179.0)) ≈ 2.0
end
