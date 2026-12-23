# Software in the loop: the F-16 autopilot runs as a second process and talks to the sim only over
# UDP on 127.0.0.1. The sim sends sensor packets, the flight computer answers with commands.
#
# Packet layout, little endian:
#
#   offset  size  field
#        0     4  magic      0x36314648 ("HF16")
#        4     1  version    1
#        5     1  type       1 sensor, 2 command, 3 shutdown
#        6     2  count      number of Float64 in the payload (16, 5, 0)
#        8     4  sequence   UInt32, counted by the sender
#       12     8  sim time   Float64, s
#       20    8n  payload    Float64
#   20+8n     4  checksum   CRC32C of every byte before it
#
# Sensor payload (the arguments of f16_flight_computer, in order): alt_ft, keas, alpha_deg,
# beta_deg, roll_deg, pitch_deg, yaw_deg, p, q, r (rad/s), keas_cmd, alt_cmd_ft, course_cmd_deg,
# latdev_ft, throttle_trim, stick_trim. 152 bytes.
# Command payload: elevator_deg, aileron_deg, rudder_deg, power_lever_pct, sequence number of the
# sensor packet it answers. 64 bytes.
# Shutdown: no payload. 24 bytes.
#
# Sockets are plain POSIX calls: receive never allocates and never goes through Julia's scheduler.

export SITLFaults, SITLStats, run_sitl, with_flight_computer, flight_computer_main, f16_case131,
       f16_step_check, f16_latency_sweep, timing_summary

# ---- packets ----

const PACKET_MAGIC = 0x36314648
const PACKET_VERSION = 0x01
const PACKET_SENSOR = 0x01
const PACKET_COMMAND = 0x02
const PACKET_SHUTDOWN = 0x03
const PACKET_MAX = 512        # receive buffer, larger than any packet

payload_count(type) = type == PACKET_SENSOR ? 16 : type == PACKET_COMMAND ? 5 :
                      type == PACKET_SHUTDOWN ? 0 : -1
packet_bytes(n) = 24 + 8n

const _CRC32C = Tuple(begin
    c = UInt32(i)
    for _ in 1:8
        c = isodd(c) ? (c >> 1) ⊻ 0x82f63b78 : c >> 1
    end
    c
end for i in 0:255)

function crc32c_short(buf::Vector{UInt8}, n::Int)
    c = 0xffffffff
    for i in 1:n
        c = _CRC32C[((c ⊻ buf[i]) & 0xff) + 1] ⊻ (c >> 8)
    end
    ~c
end

@inline function _put!(buf, off, v::Unsigned)
    for i in 0:sizeof(v)-1
        buf[off+i+1] = (v >> 8i) % UInt8
    end
end
@inline function _get(::Type{T}, buf, off) where {T<:Unsigned}
    v = zero(T)
    for i in 0:sizeof(T)-1
        v |= T(buf[off+i+1]) << 8i
    end
    v
end

"Decoded packet. Reused: `payload` holds 16 values and the first `n` are valid."
mutable struct Packet
    type::UInt8
    seq::UInt32
    t::Float64
    n::Int
    payload::Vector{Float64}
end
Packet() = Packet(0x00, UInt32(0), 0.0, 0, zeros(16))

"Write a packet into `buf` and return its length in bytes."
function encode_packet!(buf::Vector{UInt8}, type::UInt8, seq::UInt32, t::Float64, values::Tuple)
    n = length(values)
    n == payload_count(type) || throw(ArgumentError("wrong payload size for packet type $type"))
    _put!(buf, 0, PACKET_MAGIC)
    buf[5] = PACKET_VERSION
    buf[6] = type
    _put!(buf, 6, UInt16(n))
    _put!(buf, 8, seq)
    _put!(buf, 12, reinterpret(UInt64, t))
    _put_values!(buf, 20, values)
    _put!(buf, 20 + 8n, crc32c_short(buf, 20 + 8n))
    packet_bytes(n)
end
@inline _put_values!(buf, off, ::Tuple{}) = nothing
@inline _put_values!(buf, off, v::Tuple) =
    (_put!(buf, off, reinterpret(UInt64, Float64(v[1]))); _put_values!(buf, off + 8, Base.tail(v)))

"Counts of rejected packets by reason."
mutable struct Rejects
    length::Int
    magic::Int
    version::Int
    type::Int
    checksum::Int
end
Rejects() = Rejects(0, 0, 0, 0, 0)
total(r::Rejects) = r.length + r.magic + r.version + r.type + r.checksum

"Decode `len` bytes of `buf` into `p`. Returns false and counts the reason for a bad packet."
function decode_packet!(p::Packet, buf::Vector{UInt8}, len::Integer, r::Rejects = Rejects())
    (packet_bytes(0) <= len <= length(buf)) || (r.length += 1; return false)
    _get(UInt32, buf, 0) == PACKET_MAGIC || (r.magic += 1; return false)
    buf[5] == PACKET_VERSION || (r.version += 1; return false)
    type = buf[6]
    n = payload_count(type)
    n >= 0 || (r.type += 1; return false)
    (len == packet_bytes(n) && _get(UInt16, buf, 6) == n) || (r.length += 1; return false)
    _get(UInt32, buf, 20 + 8n) == crc32c_short(buf, 20 + 8n) || (r.checksum += 1; return false)
    p.type = type
    p.seq = _get(UInt32, buf, 8)
    p.t = reinterpret(Float64, _get(UInt64, buf, 12))
    p.n = n
    for i in 1:n
        p.payload[i] = reinterpret(Float64, _get(UInt64, buf, 20 + 8 * (i - 1)))
    end
    true
end

# ---- UDP on the loopback address only ----

const _MSG_DONTWAIT = Sys.isapple() ? Cint(0x80) : Cint(0x40)

struct _PollFd
    fd::Cint
    events::Cshort
    revents::Cshort
end

struct UDPPort
    fd::Cint
    port::Int
    addr::Vector{UInt8}          # sender of the last packet (sockaddr_in)
    addrlen::Base.RefValue{UInt32}
    poll::Base.RefValue{_PollFd}
end

# sockaddr_in for 127.0.0.1:port
function _loopback(port)
    a = zeros(UInt8, 16)
    if Sys.isapple()
        a[1] = 16; a[2] = 2
    else
        a[1] = 2
    end
    a[3] = (port >> 8) % UInt8; a[4] = port % UInt8
    a[5] = 127; a[8] = 1
    a
end

"Open a UDP socket bound to 127.0.0.1. Port 0 takes a free one."
function udp_open(port::Integer = 0)
    fd = @ccall socket(2::Cint, 2::Cint, 0::Cint)::Cint       # AF_INET, SOCK_DGRAM
    fd >= 0 || error("socket failed, errno $(Libc.errno())")
    a = _loopback(port)
    if (@ccall bind(fd::Cint, a::Ptr{UInt8}, 16::UInt32)::Cint) != 0
        e = Libc.errno(); @ccall close(fd::Cint)::Cint
        error("cannot bind 127.0.0.1:$port, errno $e")
    end
    len = Ref{UInt32}(16)
    (@ccall getsockname(fd::Cint, a::Ptr{UInt8}, len::Ref{UInt32})::Cint) == 0 || error("getsockname failed")
    UDPPort(fd, Int(a[3]) << 8 | a[4], a, len, Ref(_PollFd(fd, 1, 0)))
end
udp_close(s::UDPPort) = (@ccall close(s.fd::Cint)::Cint; nothing)
udp_connect(s::UDPPort, port) = (a = _loopback(port);
    (@ccall connect(s.fd::Cint, a::Ptr{UInt8}, 16::UInt32)::Cint) == 0 || error("connect failed"))

# Errors (a dead peer gives ECONNREFUSED) are treated like a lost packet.
udp_send(s::UDPPort, buf, n) = @ccall send(s.fd::Cint, buf::Ptr{UInt8}, n::Csize_t, 0::Cint)::Cssize_t
udp_recv(s::UDPPort, buf) =
    @ccall recv(s.fd::Cint, buf::Ptr{UInt8}, length(buf)::Csize_t, _MSG_DONTWAIT::Cint)::Cssize_t
function udp_recvfrom(s::UDPPort, buf)
    s.addrlen[] = 16
    @ccall recvfrom(s.fd::Cint, buf::Ptr{UInt8}, length(buf)::Csize_t, _MSG_DONTWAIT::Cint,
                    s.addr::Ptr{UInt8}, s.addrlen::Ref{UInt32})::Cssize_t
end
udp_reply(s::UDPPort, buf, n) = @ccall sendto(s.fd::Cint, buf::Ptr{UInt8}, n::Csize_t, 0::Cint,
    s.addr::Ptr{UInt8}, s.addrlen[]::UInt32)::Cssize_t
"Wait up to `seconds` for a packet (millisecond resolution)."
function udp_wait(s::UDPPort, seconds)
    ms = Cint(clamp(ceil(Int, 1000seconds), 0, 60_000))
    (@ccall gc_safe = true poll(s.poll::Ref{_PollFd}, 1::Culong, ms::Cint)::Cint) > 0
end

_since(t0) = (time_ns() - t0) / 1e9

# ---- flight computer (second process) ----

# Sensor packet in, command packet out. Uses nothing but the packet and the control law.
function _fc_answer!(out::Vector{UInt8}, p::Packet, seq::UInt32)
    s = p.payload
    el, ail, rud, pla = f16_flight_computer(s[1], s[2], s[3], s[4], s[5], s[6], s[7], s[8],
                                            s[9], s[10], s[11], s[12], s[13], s[14], s[15], s[16])
    encode_packet!(out, PACKET_COMMAND, seq, p.t, (el, ail, rud, pla, Float64(p.seq)))
end

"""
    flight_computer_main(; port = 0, idle = 5.0, startup = 20.0, io = stdout) -> reason

Serve sensor packets on 127.0.0.1:port. Prints `LISTENING <port>` when ready. Returns `:shutdown`
on a shutdown packet, or `:silence` after `idle` seconds without a good packet (`startup` seconds
before the first one).
"""
function flight_computer_main(; port = 0, idle = 5.0, startup = max(20.0, idle), io = stdout)
    sock = udp_open(port)
    inbuf = zeros(UInt8, PACKET_MAX); out = zeros(UInt8, PACKET_MAX)
    p = Packet(); rejects = Rejects()
    # compile the whole path before saying ready
    n = encode_packet!(inbuf, PACKET_SENSOR, UInt32(0), 0.0,
                       (1e4, 335.0, 2.6, 0.0, 0.0, 2.6, 45.0, 0.0, 0.0, 0.0, 335.0, 1e4, 45.0, 0.0, 0.5, 0.0))
    decode_packet!(p, inbuf, n, rejects) && _fc_answer!(out, p, UInt32(0))
    println(io, "LISTENING ", sock.port); flush(io)
    seq = UInt32(0); limit = Float64(startup); last = time_ns(); reason = :silence
    running = true
    while running
        udp_wait(sock, 0.1)
        while running
            len = udp_recvfrom(sock, inbuf)
            len < 0 && break
            decode_packet!(p, inbuf, len, rejects) || continue
            last = time_ns(); limit = Float64(idle)
            if p.type == PACKET_SHUTDOWN
                reason = :shutdown; running = false
            elseif p.type == PACKET_SENSOR
                seq += UInt32(1)
                udp_reply(sock, out, _fc_answer!(out, p, seq))
            end
        end
        running && _since(last) > limit && (running = false)
    end
    udp_close(sock)
    println(io, "EXIT reason=", reason, " answered=", Int(seq), " rejected=", total(rejects)); flush(io)
    reason
end

# ---- the sim's end of the link ----

mutable struct FCLink
    sock::UDPPort
    proc::Base.Process
    out::Vector{UInt8}
    inbuf::Vector{UInt8}
    packet::Packet
    seq::UInt32             # keeps rising across runs, so old replies are recognised
end

const FC_SCRIPT = joinpath("scripts", "flight_computer.jl")

"""
    with_flight_computer(f; idle = 5.0)

Start scripts/flight_computer.jl as a child process on a free port, call `f(link)`, then send it a
shutdown packet. The child is waited for, and killed if it does not leave. Only this child is touched.
The child leaves on its own after `idle` seconds without a packet.
"""
function with_flight_computer(f; idle = 5.0)
    root = pkgdir(@__MODULE__)
    cmd = `$(Base.julia_cmd()) --project=$root --startup-file=no -t 1 $(joinpath(root, FC_SCRIPT)) --port 0 --idle $idle`
    proc = open(pipeline(cmd; stderr = stderr), "r")
    sock = nothing
    try
        guard = Timer(_ -> process_running(proc) && kill(proc), 120)
        line = readline(proc)
        close(guard)
        startswith(line, "LISTENING ") || error("flight computer did not start: '$line'")
        sock = udp_open()
        udp_connect(sock, parse(Int, split(line)[2]))
        link = FCLink(sock, proc, zeros(UInt8, PACKET_MAX), zeros(UInt8, PACKET_MAX), Packet(), UInt32(0))
        f(link)
    finally
        if sock !== nothing
            buf = zeros(UInt8, packet_bytes(0))
            n = encode_packet!(buf, PACKET_SHUTDOWN, UInt32(0), 0.0, ())
            for _ in 1:3
                process_running(proc) || break
                udp_send(sock, buf, n)
                timedwait(() -> process_exited(proc), 0.5; pollint = 0.01)
            end
            udp_close(sock)
        end
        if timedwait(() -> process_exited(proc), 2.0; pollint = 0.01) !== :ok
            kill(proc)
            timedwait(() -> process_exited(proc), 2.0; pollint = 0.01) === :ok || kill(proc, Base.SIGKILL)
        end
        wait(proc)
    end
end

# ---- faults and sensors (sim side) ----

"""
    SITLFaults(; latency = 0, loss = 0.0, noise = 0.0, seed = 1)

`latency`: sensor age in frames. `loss`: probability that a packet is lost, each way. `noise`: scale
on Gaussian noise with the standard deviations in `SENSOR_SIGMA` (1 = those values).
"""
Base.@kwdef struct SITLFaults
    latency::Int = 0
    loss::Float64 = 0.0
    noise::Float64 = 0.0
    seed::Int = 1
end

# alt ft, keas kt, alpha, beta, roll, pitch, yaw deg, p, q, r rad/s. Assumed, not from NASA.
const SENSOR_SIGMA = (1.0, 0.5, 0.1, 0.1, 0.1, 0.1, 0.1, 0.002, 0.002, 0.002)

"Counts and timing of one SITL run. Times are in ms. `loss_of_command` is the sim time, NaN if never."
mutable struct SITLStats
    frames::Int
    sent::Int                # sensor packets sent
    answered::Int            # commands received for them
    injected_lost::Int       # packets the fault injector removed
    missed::Int              # frames that ran on an older command
    late::Int                # commands that came after their frame
    unanswered::Int          # sensor packets never answered
    resent::Int              # lockstep retries
    overruns::Int            # frames whose work ran past the frame edge
    loss_of_command::Float64
    rejects::Rejects
    compute_ms::Vector{Float64}
    jitter_ms::Vector{Float64}
    gc_pauses::Int
    gc_ms::Float64
    wall_s::Float64
end
SITLStats() = SITLStats(0, 0, 0, 0, 0, 0, 0, 0, 0, NaN, Rejects(), Float64[], Float64[], 0, 0.0, 0.0)

"(median, p99, max) of a timing vector, or zeros if empty."
timing_summary(v) = isempty(v) ? (median = 0.0, p99 = 0.0, max = 0.0) :
    (median = median(v), p99 = quantile(v, 0.99), max = maximum(v))

# The controller given to simulate(). `link === nothing` calls the control law in this process.
mutable struct SITLController{L}
    const ap::F16Autopilot
    const link::L
    const faults::SITLFaults
    const stats::SITLStats
    const dt::Float64
    const realtime::Bool
    const watchdog::Float64                 # s
    const spin_ns::Int64
    const on_frame::Function                # called with the frame number, for tests
    const history::Vector{NTuple{11,Float64}}   # delay line: 10 sensors and lateral deviation
    const noise_rng::Xoshiro
    const loss_rng::Xoshiro
    const down_lost::Vector{Bool}           # injected command loss by sequence number, ring
    u::SVector{4,Float64}                   # held command
    held::UInt32                            # sensor sequence the held command answers
    first_seq::UInt32
    frame::Int
    t0::UInt64
    released::UInt64
    last_rx::UInt64
end

function SITLController(ap, link, faults, u0; dt, realtime = false, watchdog = 1.0, spin = 2e-3,
                        on_frame = Returns(nothing))
    faults.latency >= 0 || throw(ArgumentError("latency is in whole frames, 0 or more"))
    SITLController(ap, link, faults, SITLStats(), dt, realtime, Float64(watchdog), round(Int64, 1e9spin),
                   on_frame, Vector{NTuple{11,Float64}}(undef, faults.latency + 1), Xoshiro(faults.seed),
                   Xoshiro(faults.seed + 7919), fill(false, 4096), SVector{4,Float64}(u0), UInt32(0),
                   UInt32(0), 0, UInt64(0), UInt64(0), UInt64(0))
end

# The 16 inputs of the control law for this frame, same arithmetic as F16Autopilot.
function _sample!(c::SITLController, t, fc)
    ap = c.ap
    latdev = ap.track ? _cross_track_ft(ap.lat0, ap.lon0, ap.course0, fc.lat, fc.lon) -
                        _command(ap.changes, :lateral_offset_ft, ap.offset_ft, t) : 0.0
    s = f16_sensors(fc)
    if c.faults.noise != 0
        s = ntuple(i -> s[i] + c.faults.noise * SENSOR_SIGMA[i] * randn(c.noise_rng), Val(10))
    end
    now = (s..., latdev)
    n = length(c.history)
    c.frame == 0 && fill!(c.history, now)
    c.history[mod(c.frame, n)+1] = now
    d = c.history[mod(c.frame - c.faults.latency, n)+1]
    (ntuple(i -> d[i], Val(10))...,
     _command(ap.changes, :keas, ap.keas, t), _command(ap.changes, :alt_ft, ap.alt_ft, t),
     _command(ap.changes, :course_deg, ap.course_deg, t), d[11], ap.throttle_trim, ap.stick_trim)
end

_lose(c) = c.faults.loss > 0 && rand(c.loss_rng) < c.faults.loss

function (c::SITLController)(t, x, fc::FlightCondition)
    c.on_frame(c.frame)
    inputs = _sample!(c, t, fc)
    up, down = _lose(c), _lose(c)          # always drawn in the same order
    if c.link === nothing
        _direct!(c, inputs, up, down)
    elseif c.realtime
        _realtime!(c, t, inputs, up, down)
    else
        _lockstep!(c, t, inputs, up, down)
    end
    c.frame += 1
    c.stats.frames += 1
    c.u
end

function _direct!(c, inputs, up, down)
    up && (c.stats.injected_lost += 1; return)
    down && (c.stats.injected_lost += 1; return)
    c.u = SVector(f16_flight_computer(inputs...))
    nothing
end

# Take the next good command packet off the socket. false when there is none.
function _next_command!(c)
    l = c.link
    while true
        len = udp_recv(l.sock, l.inbuf)
        len < 0 && return false
        decode_packet!(l.packet, l.inbuf, len, c.stats.rejects) || continue
        l.packet.type == PACKET_COMMAND && return true
        c.stats.rejects.type += 1
    end
end
_answers(l) = unsafe_trunc(UInt32, l.packet.payload[5])
_command_of(l) = SVector(l.packet.payload[1], l.packet.payload[2], l.packet.payload[3], l.packet.payload[4])

function _lockstep!(c, t, inputs, up, down)
    l = c.link; st = c.stats
    isnan(st.loss_of_command) || return        # lost: hold, stop waiting
    l.seq += UInt32(1)
    up && (st.injected_lost += 1; return)
    n = encode_packet!(l.out, PACKET_SENSOR, l.seq, t, inputs)
    udp_send(l.sock, l.out, n); st.sent += 1
    start = time_ns(); retry = start
    while true
        while _next_command!(c)
            _answers(l) == l.seq || continue   # reply to an older or repeated packet
            st.answered += 1
            down ? (st.injected_lost += 1) : (c.u = _command_of(l))
            return
        end
        if _since(start) > c.watchdog
            st.loss_of_command = t
            return
        end
        if _since(retry) > 0.2
            udp_send(l.sock, l.out, n); st.resent += 1; retry = time_ns()
        end
        udp_wait(l.sock, 0.01)
    end
end

# Frame edge at deadline: sleep to within `spin` of it, then spin.
function _wait_until(deadline::UInt64, spin_ns)
    left = Int64(deadline) - Int64(time_ns()) - spin_ns
    left > 0 && Libc.systemsleep(left / 1e9)
    while time_ns() < deadline
    end
end

# Send the sensors, wait for the frame edge (never for the flight computer), then use the newest
# command that has arrived. A command that makes it inside its frame gives the lockstep trajectory.
function _realtime!(c, t, inputs, up, down)
    l = c.link; st = c.stats
    lost_command = !isnan(st.loss_of_command)
    l.seq += UInt32(1)
    seq = l.seq
    c.down_lost[mod(seq, 4096)+1] = down
    if c.frame == 0
        c.first_seq = seq; c.held = seq - UInt32(1)
    end
    if !lost_command
        if up
            st.injected_lost += 1
        else
            udp_send(l.sock, l.out, encode_packet!(l.out, PACKET_SENSOR, seq, t, inputs))
            st.sent += 1
        end
    end
    now = time_ns()
    if c.frame == 0
        c.t0 = now; c.last_rx = now
    else
        push!(st.compute_ms, (now - c.released) / 1e6)
    end
    period = round(Int64, 1e9 * c.dt)
    deadline = c.t0 + UInt64((c.frame + 1) * period)
    now > deadline && (st.overruns += 1)
    _wait_until(deadline, c.spin_ns)
    c.released = time_ns()
    push!(st.jitter_ms, (c.released - deadline) / 1e6)
    lost_command && return
    _drain!(c, seq)
    c.held == seq || (st.missed += 1)
    (c.released - c.last_rx) / 1e9 > c.watchdog && (st.loss_of_command = t)
    nothing
end

function _drain!(c, current)
    l = c.link; st = c.stats
    while _next_command!(c)
        a = _answers(l)
        (c.first_seq <= a <= current) || continue      # left over from an earlier run
        st.answered += 1
        a < current && (st.late += 1)
        if c.down_lost[mod(a, 4096)+1]
            st.injected_lost += 1
        elseif a > c.held
            c.u = _command_of(l); c.held = a; c.last_rx = c.released
        end
    end
end

# ---- runs ----

"NASA case 13.1: F-16 trimmed at 10,013 ft and 400 ft/s north and east, +100 ft command at t = 5 s."
function f16_case131(env::Environment = Environment())
    trim = f16_trim(env; lat = 36.01916667DEG, lon = -75.67444444DEG, alt = 10013FT,
                    v_ned = SVector(400.0, 400.0, 0.0) * FT)
    (veh = F16(), env = env, trim = trim, ap = F16Autopilot(trim; changes = [(5.0, :alt_ft, 10113.0)]))
end

"""
    run_sitl(case = f16_case131(); link = nothing, mode = :lockstep, rate = 100.0, duration = 60.0,
             faults = SITLFaults(), watchdog = 1.0, save_every = 1, warmup = true,
             on_frame) -> (traj, stats)

Fly `case` with the autopilot behind `link` (from `with_flight_computer`), or in this process when
`link === nothing`. `mode` is `:lockstep` (wait for each command) or `:realtime` (paced to the wall
clock at `rate` Hz, needs a link). `watchdog` is the silence, in seconds, that counts as loss of
command: the last command is then held to the end of the run. `on_frame(k)` is called at the start
of each frame (for fault tests).
"""
function run_sitl(case = f16_case131(); link = nothing, mode::Symbol = :lockstep, rate = 100.0,
                  duration = 60.0, faults::SITLFaults = SITLFaults(), watchdog = 1.0,
                  save_every = 1, warmup = true, spin = 2e-3, on_frame = Returns(nothing))
    mode in (:lockstep, :realtime) || throw(ArgumentError("mode is :lockstep or :realtime"))
    realtime = mode === :realtime
    realtime && link === nothing && throw(ArgumentError("real time mode needs a flight computer link"))
    dt = 1 / rate
    make(hook = Returns(nothing)) =
        SITLController(case.ap, link, faults, case.trim.u; dt, realtime, watchdog, spin, on_frame = hook)
    fly(c, tf) = simulate(case.veh, case.env, case.trim.x0; dt, tf, controller = c, save_every)
    # compile before the clock starts, then collect the garbage that left
    warmup && fly(make(), 20dt)
    realtime && GC.gc()
    c = make(on_frame)
    gc0 = Base.gc_num()
    start = time_ns()
    traj = fly(c, duration)
    st = c.stats
    st.wall_s = _since(start)
    gc = Base.GC_Diff(Base.gc_num(), gc0)
    st.gc_pauses = gc.pause; st.gc_ms = gc.total_time / 1e6
    if realtime
        udp_wait(link.sock, 0.05)
        c.released = time_ns()
        isnan(st.loss_of_command) && _drain!(c, link.seq)
    end
    link === nothing || (st.unanswered = st.sent - st.answered)
    (traj, st)
end

# ---- latency study ----

"""
    f16_step_check(traj; command = 10113.0) -> NamedTuple

Limits for the altitude step, fixed before the sweep was run: alpha and beta stay inside NASA's aero
tables (-10 to 45 deg, +-30 deg), altitude stays between 9,913 and 10,213 ft (no more than one step
size outside the move), and over the last 10 s it is within 2 ft of the command with the pitch rate
under 0.5 deg/s. Needs the whole trajectory.

`clean` was added after review, because those limits let a steady elevator oscillation through: it also
asks that the elevator move less than 1 deg peak to peak over the last 10 s.
"""
function f16_step_check(tr::Trajectory; command = 10113.0)
    alt = [f.alt / FT for f in tr.fc]
    tail = findall(>=(tr.t[end] - 10 - 1e-9), tr.t)
    alpha = extrema(f.alpha / DEG for f in tr.fc)
    beta = maximum(abs(f.beta) / DEG for f in tr.fc)
    finite = all(x -> all(isfinite, x), tr.x)
    peak = maximum(alt); low = minimum(alt)
    err = maximum(abs(alt[i] - command) for i in tail)
    q = maximum(abs(tr.fc[i].omega_n[2]) / DEG for i in tail)
    elevator = maximum(abs(u[1]) for u in tr.u)
    lo, hi = extrema(tr.u[i][1] for i in tail)
    swing = hi - lo
    reasons = String[]
    finite || push!(reasons, "not finite")
    (-10 <= alpha[1] && alpha[2] <= 45 && beta <= 30) || push!(reasons, "outside aero tables")
    (low >= 9913 && peak <= 10213) || push!(reasons, "altitude limit")
    (err <= 2 && q <= 0.5) || push!(reasons, "not settled")
    (ok = isempty(reasons), clean = isempty(reasons) && swing < 1, tail_elevator_swing_deg = swing, peak_ft = peak, min_ft = low, tail_error_ft = err, tail_q_deg_s = q,
     max_elevator_deg = elevator, max_alpha_deg = alpha[2], reason = join(reasons, ", "))
end

"""
    f16_latency_sweep(latencies = 0:60; case = f16_case131(), duration = 60.0) -> Vector

Case 13.1 at 100 Hz with the sensors `L` frames old, in this process. One row per latency:
`f16_step_check` plus `latency`.
"""
f16_latency_sweep(latencies = 0:60; case = f16_case131(), duration = 60.0) =
    [merge((latency = L,), f16_step_check(run_sitl(case; duration, faults = SITLFaults(latency = L),
                                                   warmup = false)[1])) for L in latencies]
