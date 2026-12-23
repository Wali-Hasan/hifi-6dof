using Test, Hifi6DOF, StaticArrays
using Hifi6DOF: Packet, Rejects, encode_packet!, decode_packet!, crc32c_short,
                PACKET_SENSOR, PACKET_COMMAND, PACKET_SHUTDOWN, PACKET_MAX,
                udp_open, udp_close, udp_connect, udp_send, udp_recv, udp_wait, FC_SCRIPT

encode_allocs(buf, v) = @allocated encode_packet!(buf, PACKET_SENSOR, UInt32(1), 0.5, v)
decode_allocs(p, buf, n, r) = @allocated decode_packet!(p, buf, n, r)

@testset "SITL" begin
    @testset "packets" begin
        check = Vector{UInt8}("123456789")
        @test crc32c_short(check, length(check)) == 0xe3069283

        buf = zeros(UInt8, PACKET_MAX); p = Packet(); r = Rejects()
        values = ntuple(i -> i == 1 ? -0.0 : i == 2 ? 1.0e-300 : i * pi, 16)
        n = encode_packet!(buf, PACKET_SENSOR, UInt32(77), 12.5, values)
        @test n == 152
        @test decode_packet!(p, buf, n, r)
        @test (p.type, p.seq, p.t, p.n) == (PACKET_SENSOR, 77, 12.5, 16)
        @test all(p.payload[i] === values[i] for i in 1:16)
        @test buf[1:4] == UInt8[0x48, 0x46, 0x31, 0x36]          # little endian "HF16"
        @test encode_packet!(buf, PACKET_COMMAND, UInt32(1), 0.0, (1.0, 2.0, 3.0, 4.0, 5.0)) == 64
        @test encode_packet!(buf, PACKET_SHUTDOWN, UInt32(1), 0.0, ()) == 24
        @test_throws ArgumentError encode_packet!(buf, PACKET_COMMAND, UInt32(1), 0.0, (1.0,))
        encode_allocs(buf, values); decode_allocs(p, buf, n, r)
        @test encode_allocs(buf, values) == 0
        @test decode_allocs(p, buf, n, r) == 0

        encode_packet!(buf, PACKET_SENSOR, UInt32(77), 12.5, values)
        good = copy(buf)
        bad(i) = (b = copy(good); b[i] ⊻= 0x01; b)
        r = Rejects()
        @test !decode_packet!(p, bad(1), n, r) && r.magic == 1
        @test !decode_packet!(p, bad(5), n, r) && r.version == 1
        @test !decode_packet!(p, bad(6), n, r)                   # sensor becomes type 0
        @test r.type == 1
        @test !decode_packet!(p, good, n - 1, r) && !decode_packet!(p, good, 3, r)
        @test !decode_packet!(p, good, 0, r) && !decode_packet!(p, good, PACKET_MAX + 1, r)
        @test r.length == 4
        @test !decode_packet!(p, bad(40), n, r) && !decode_packet!(p, bad(n), n, r)
        @test r.checksum == 2
        # every single flipped bit is caught
        @test !any(decode_packet!(p, (b = copy(good); b[i] ⊻= 0x01 << k; b), n) for i in 1:n, k in 0:7)
    end

    case = f16_case131()
    direct(; kw...) = run_sitl(case; kw...)[1]

    @testset "in process matches F16Autopilot" begin
        plain = simulate(case.veh, case.env, case.trim.x0; dt = 0.01, tf = 60.0, controller = case.ap)
        here = direct()
        @test here.x == plain.x && here.u == plain.u
    end

    proc = Ref{Base.Process}()
    with_flight_computer() do link
        proc[] = link.proc

        @testset "lockstep through a second process is bit for bit" begin
            plain = simulate(case.veh, case.env, case.trim.x0; dt = 0.01, tf = 60.0, controller = case.ap)
            tr, st = run_sitl(case; link, watchdog = 5.0)
            @test tr.t == plain.t
            @test all(reinterpret(UInt64, [v for x in tr.x for v in x]) .==
                      reinterpret(UInt64, [v for x in plain.x for v in x]))
            @test tr.u == plain.u
            @test st.sent == st.answered == length(plain.t)
            @test isnan(st.loss_of_command) && Hifi6DOF.total(st.rejects) == 0
        end

        @testset "faults are seeded and the same in process and over UDP" begin
            faults = SITLFaults(latency = 2, loss = 0.2, noise = 1.0, seed = 3)
            a = direct(; faults, duration = 8.0)
            b, st = run_sitl(case; link, faults, duration = 8.0, watchdog = 5.0)
            @test a.x == b.x && a.u == b.u
            @test st.injected_lost > 100
            @test a.x == direct(; faults, duration = 8.0).x
            @test a.x != direct(; faults = SITLFaults(latency = 2, loss = 0.2, noise = 1.0, seed = 4), duration = 8.0).x
        end

        @testset "corrupt packets do not stop the flight computer" begin
            udp_send(link.sock, zeros(UInt8, 10), 10)
            udp_send(link.sock, rand(UInt8, 152), 152)
            tr, st = run_sitl(case; link, duration = 0.5, watchdog = 5.0)
            @test st.answered == st.sent == 51
        end

        @testset "real time" begin
            tr, st = run_sitl(case; link, mode = :realtime, duration = 3.0, watchdog = 2.0)
            @test st.frames == 301 && length(tr.t) == 301
            @test 2.9 < st.wall_s < 6.0
            @test st.answered >= 0.8 * st.sent
            @test st.missed <= 60
            @test length(st.jitter_ms) == 301 && all(>=(0), st.jitter_ms)
            @test isnan(st.loss_of_command)
        end
    end
    @testset "child leaves on shutdown" begin
        @test process_exited(proc[]) && success(proc[])
    end

    @testset "loss of command: flight computer killed" begin
        child = Ref{Base.Process}()
        tr, st = with_flight_computer() do link
            child[] = link.proc
            run_sitl(case; link, mode = :realtime, duration = 2.0, watchdog = 0.2,
                     on_frame = k -> k == 100 && kill(link.proc, Base.SIGKILL))
        end
        @test 1.1 <= st.loss_of_command <= 1.6
        @test tr.t[end] == 2.0
        @test all(==(tr.u[end]), tr.u[end-30:end])
        @test process_exited(child[])
    end

    @testset "loss of command: flight computer hung" begin
        stop = Sys.isapple() ? 17 : 19                           # SIGSTOP
        child = Ref{Base.Process}()
        tr, st = with_flight_computer() do link
            child[] = link.proc
            run_sitl(case; link, duration = 2.0, watchdog = 0.3,
                     on_frame = k -> k == 100 && kill(link.proc, stop))
        end
        @test st.loss_of_command == 1.0
        @test tr.t[end] == 2.0
        @test all(==(tr.u[end]), tr.u[end-90:end])
        @test process_exited(child[])                            # killed by the sim
    end

    @testset "child leaves by itself after silence" begin
        root = pkgdir(Hifi6DOF)
        cmd = `$(Base.julia_cmd()) --project=$root --startup-file=no -t 1 $(joinpath(root, FC_SCRIPT)) --port 0 --idle 1`
        child = open(cmd, "r")
        sock = udp_open()
        try
            udp_connect(sock, parse(Int, split(readline(child))[2]))
            buf = zeros(UInt8, PACKET_MAX)
            n = encode_packet!(buf, PACKET_SENSOR, UInt32(1), 0.0,
                               (1e4, 335.0, 2.6, 0.0, 0.0, 2.6, 45.0, 0.0, 0.0, 0.0, 335.0, 1e4, 45.0, 0.0, 0.5, 0.0))
            udp_send(sock, buf, n)
            @test udp_wait(sock, 5.0)
            @test udp_recv(sock, buf) == 64
            @test timedwait(() -> process_exited(child), 6.0) === :ok
            @test occursin("reason=silence answered=1", read(child, String))
        finally
            udp_close(sock)
            process_running(child) && kill(child)
        end
    end
end
