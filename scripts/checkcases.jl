# Run NASA atmospheric check cases 1 to 10, print the comparison table, write trajectories to out/.
# Usage: julia --project=. scripts/checkcases.jl
using Hifi6DOF, DelimitedFiles, Printf

const OUT = joinpath(@__DIR__, "..", "out")
const COLUMNS = ["altitudeMsl_ft", "latitude_deg", "longitude_deg",
                 "feVelocity_ft_s_X", "feVelocity_ft_s_Y", "feVelocity_ft_s_Z",
                 "eulerAngle_deg_Roll", "eulerAngle_deg_Pitch", "eulerAngle_deg_Yaw",
                 "bodyAngularRateWrtEi_deg_s_Roll", "bodyAngularRateWrtEi_deg_s_Pitch",
                 "bodyAngularRateWrtEi_deg_s_Yaw"]

function write_csv(path, traj, earth; every = 10)      # every 0.1 s at dt = 0.01
    s = trajectory_signals(traj, earth)
    open(path, "w") do io
        writedlm(io, permutedims(["time"; COLUMNS]), ',')
        writedlm(io, hcat(traj.t, (s[c] for c in COLUMNS)...)[1:every:end, :], ',')
    end
end

sci(v) = @sprintf("%.1e", v)

function main()
    mkpath(OUT)
    println("Max absolute difference over the run. Ours: to the closest NASA sim. NASA: largest between")
    println("any two NASA sims / typical (median) distance from a sim to its closest neighbour.\n")
    println("| Case | Max altitude ft (ours, NASA) | Position ft (ours, NASA) | Velocity ft/s (ours, NASA) | Attitude deg (ours, NASA) |")
    println("|---|---|---|---|---|")
    for n in 1:10
        case = atmos_case(n)
        refs = load_references(case)
        traj = run_case(case)
        ours, wide, typ = nearest(traj, refs), spread(refs), neighbour_spread(refs)
        cell(k) = "$(sci(ours[k][1])) (sim $(ours[k][2])), $(sci(wide[k])) / $(sci(typ[k]))"
        println("| $n $(case.folder[10:end]) | ",
                join((cell(k) for k in ("altitudeMsl_ft", "position_ft", "velocity_ft_s", "attitude_deg")), " | "), " |")
        write_csv(joinpath(OUT, @sprintf("atmos_%02d.csv", n)), traj, case.env.earth)
    end
    println("\nCase 3 with damping on inertial rates, against sim 4:")
    case = atmos_case(3; rates = :inertial)
    d = compare(run_case(case), load_reference(case, 4))
    println("attitude $(sci(d["attitude_deg"])) deg, rate $(sci(d["rate_deg_s"])) deg/s")
end

main()
