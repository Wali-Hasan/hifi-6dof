# The flight computer process.
#   julia --project=. scripts/flight_computer.jl --port N [--idle 5] [--startup 20]
# Port 0 takes a free port. It prints "LISTENING <port>" and leaves on a shutdown packet or silence.
using Hifi6DOF

function main(args)
    iseven(length(args)) || error("usage: --port N [--idle seconds] [--startup seconds]")
    opt = Dict("--port" => "0", "--idle" => "5")
    for i in 1:2:length(args)
        args[i] in ("--port", "--idle", "--startup") || error("unknown option $(args[i])")
        opt[args[i]] = args[i+1]
    end
    idle = parse(Float64, opt["--idle"])
    startup = haskey(opt, "--startup") ? parse(Float64, opt["--startup"]) : max(20.0, idle)
    flight_computer_main(; port = parse(Int, opt["--port"]), idle, startup)
end

main(ARGS)
