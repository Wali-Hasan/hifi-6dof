# Run NASA atmospheric check cases 1 to 13.4, 15 and 16, print the comparison table, write
# trajectories to out/.
# Usage: julia -t 3 --project=. scripts/checkcases.jl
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

const SIGNALS = ("altitudeMsl_ft", "position_ft", "velocity_ft_s", "attitude_deg")

tag(n) = isinteger(n) ? @sprintf("%02d", Int(n)) : replace(string(n), "." => "p")

# one table row, plus what the notes under the table need
function row(n)
    case = atmos_case(n)
    refs = load_references(case)
    traj = run_case(case)
    ours, wide, typ = nearest(traj, refs), spread(refs), neighbour_spread(refs)
    cell(k) = "$(sci(ours[k][1])) (sim $(ours[k][2])), $(sci(wide[k])) / $(sci(typ[k]))"
    line = "| $n $(last(split(case.name, ": "))) | " * join(cell.(SIGNALS), " | ") * " |"
    write_csv(joinpath(OUT, "atmos_$(tag(n)).csv"), traj, case.env.earth)
    per = n > 10 ? [r.sim => compare(traj, r) for r in refs] : nothing
    outside = [k for k in SIGNALS if ours[k][1] > max(wide[k], 1e-6)]
    pair = String[]     # F-16: sims 4 and 5 fly the same trim and commands, sim 2 does not
    if n > 10
        w45 = compare(refs[2], refs[3])
        pair = [k for k in SIGNALS if min(per[2].second[k], per[3].second[k]) > w45[k]]
    end
    (; line, per, outside, pair)
end

function main()
    mkpath(OUT)
    ids = Any[1:10; 11; 12; 13.1; 13.2; 13.3; 13.4; 15; 16]
    rows = Vector{Any}(undef, length(ids))
    Threads.@threads :dynamic for i in eachindex(ids)
        rows[i] = row(ids[i])
    end

    println("Max absolute difference over the run. Ours: to the closest NASA sim. NASA: largest between")
    println("any two NASA sims / typical (median) distance from a sim to its closest neighbour.\n")
    println("| Case | Max altitude ft (ours, NASA) | Position ft (ours, NASA) | Velocity ft/s (ours, NASA) | Attitude deg (ours, NASA) |")
    println("|---|---|---|---|---|")
    foreach(r -> println(r.line), rows)

    list(f) = (o = ["$n ($(join(f(r), ", ")))" for (n, r) in zip(ids, rows) if !isempty(f(r))];
               isempty(o) ? "none" : join(o, "; "))
    println("\nFurther from every NASA sim than NASA's sims are from each other: ", list(r -> r.outside))
    println("F-16, further from sims 4 and 5 than they are from each other: ", list(r -> r.pair))
    println("\nF-16 cases against each NASA sim (position ft, attitude deg, attitude relative to ECEF deg):")
    for (n, r) in zip(ids, rows)
        r.per === nothing && continue
        println("  $n: ", join(("sim $s $(sci(d["position_ft"])), $(sci(d["attitude_deg"])), $(sci(d["attitude_ecef_deg"]))"
                                for (s, d) in r.per), " | "))
    end

    println("\nCase 13.2 with the README's 10 KEAS step, against sim 2 (which flies it):")
    case = atmos_case(13.2; keas_step = -10.0)
    d = compare(run_case(case), load_reference(case, 2))
    println("position $(sci(d["position_ft"])) ft, velocity $(sci(d["velocity_ft_s"])) ft/s, attitude $(sci(d["attitude_deg"])) deg")

    println("\nExplanations tested against sim 5 (not the baseline), position ft, velocity ft/s, attitude deg:")
    tries = Any[(n, "control law in every RK4 stage", (; continuous = true)) for n in (13.1, 13.3, 13.4)]
    push!(tries, (15, "control law sees rates relative to the Earth", (; sensor_rates = :ecef)))
    lines = Vector{String}(undef, length(tries))
    Threads.@threads :dynamic for i in eachindex(tries)
        local n, what, options = tries[i]
        local case, ref
        case = atmos_case(n)
        ref = load_reference(case, 5)
        nums(d) = join((sci(d[k]) for k in ("position_ft", "velocity_ft_s", "attitude_deg")), ", ")
        lines[i] = "  $n, $what: $(nums(compare(run_case(case), ref))) -> $(nums(compare(run_case(case; options...), ref)))"
    end
    foreach(println, lines)

    println("\nCase 3 with damping on inertial rates, against sim 4:")
    case = atmos_case(3; rates = :inertial)
    d = compare(run_case(case), load_reference(case, 4))
    println("attitude $(sci(d["attitude_deg"])) deg, rate $(sci(d["rate_deg_s"])) deg/s")
end

main()
