using Test, Hifi6DOF, StaticArrays, LinearAlgebra, Random

angle_diff(a, b) = rem(a - b, 2pi, RoundNearest)

@testset "quaternions and matrices" begin
    rng = Xoshiro(1)
    for _ in 1:200
        e = SVector(2pi * rand(rng) - pi, 0.98pi * (rand(rng) - 0.5), 2pi * rand(rng) - pi)
        q = euler_to_q(e...)
        R = qmat(q)
        v = @SVector randn(rng, 3)
        @test norm(q) ≈ 1
        @test R' * R ≈ I && det(R) ≈ 1
        @test qrot(qconj(q), qrot(q, v)) ≈ v
        @test maximum(abs, angle_diff.(q_to_euler(q), e)) < 1e-9
        p = qnormalize(@SVector randn(rng, 4))
        @test qmat(qmul(p, q)) ≈ qmat(p) * R
        r = Hifi6DOF.mat_to_q(R)
        @test min(norm(r - q), norm(r + q)) < 1e-12
    end
    # half turns reach every branch of mat_to_q
    for q in (SVector(1.0, 0, 0, 0), SVector(0, 1.0, 0, 0), SVector(0, 0, 1.0, 0), SVector(0, 0, 0, 1.0))
        r = Hifi6DOF.mat_to_q(qmat(q))
        @test min(norm(r - q), norm(r + q)) < 1e-12
    end
end

@testset "geodetic round trip" begin
    for e in (WGS84, ROUND_FIXED), lat in (-90, -89.999999, -45, 0, 30, 89.999999, 90) .* DEG,
        lon in (-179.9, -90, 0, 45, 180) .* DEG, h in (-500.0, 0.0, 9144.0, 4.0e5)
        out = Hifi6DOF.ecef_to_geodetic(e, geodetic_to_ecef(e, lat, lon, h))
        @test abs(out[1] - lat) < 1e-11
        @test abs(out[3] - h) < 1e-6
        abs(lat) < 89.9DEG && @test abs(angle_diff(out[2], lon)) < 1e-12
    end
end

# Published US Standard Atmosphere 1976 table, geometric altitude: m, K, Pa, kg/m^3
@testset "US 1976 atmosphere" begin
    for (h, T, p, rho) in ((0, 288.150, 101325.0, 1.2250), (5000, 255.676, 54048.0, 0.73643),
                           (10000, 223.252, 26500.0, 0.41351), (15000, 216.650, 12111.0, 0.19476),
                           (20000, 216.650, 5529.3, 0.088910), (30000, 226.509, 1197.0, 0.018410),
                           (50000, 270.650, 79.779, 1.0269e-3), (70000, 219.585, 5.2209, 8.2829e-5),
                           (80000, 198.639, 1.0524, 1.8458e-5))
        air = atmosphere(float(h))
        @test air.T ≈ T rtol = 1e-5
        @test air.p ≈ p rtol = 1e-4
        @test air.rho ≈ rho rtol = 1e-4
    end
    @test atmosphere(0.0).a ≈ 340.294 rtol = 1e-5
end

@testset "J2 gravity" begin
    a = WGS84.a; b = a * sqrt(1 - WGS84.e2)
    ge = gravitation(WGS84, SVector(a, 0.0, 0.0))
    gp = gravitation(WGS84, SVector(0.0, 0.0, b))
    @test ge ≈ SVector(-WGS84.mu / a^2 * (1 + 1.5 * WGS84.J2), 0, 0)
    @test gp ≈ SVector(0, 0, -WGS84.mu / b^2 * (1 - 3 * WGS84.J2 * (a / b)^2))
    # WGS-84 published normal gravity (includes J4 and higher, hence the tolerance)
    @test -ge[1] - WGS84.omega^2 * a ≈ 9.7803253 atol = 2e-4
    @test -gp[3] ≈ 9.8321849 atol = 2e-4
end

# J2 potential per unit mass. Axisymmetric and static, so energy and Hz are constants in ECI.
function potential(e, r)
    rm = norm(r)
    -e.mu / rm * (1 - e.J2 * (e.a / rm)^2 * (3 * (r[3] / rm)^2 - 1) / 2)
end

@testset "energy and momentum, dragless drop" begin
    env = Environment(WGS84)
    x0 = initial_state(env; lat = 35DEG, alt = 9000.0, v_ned = SVector(120.0, 80.0, -200.0))
    tr = simulate(Cannonball(0.0), env, x0; dt = 0.01, tf = 30.0)
    energy(x) = (x[4]^2 + x[5]^2 + x[6]^2) / 2 + potential(WGS84, SVector(x[1], x[2], x[3]))
    hz(x) = x[1] * x[5] - x[2] * x[4]
    @test maximum(x -> abs(energy(x) / energy(x0) - 1), tr.x) < 1e-12
    @test maximum(x -> abs(hz(x) / hz(x0) - 1), tr.x) < 1e-12
end

@testset "torque-free brick" begin
    env = Environment(WGS84)
    veh = Brick()
    x0 = initial_state(env; alt = 9000.0, omega_n = SVector(10.0, 20.0, 30.0) * DEG)
    tr = simulate(veh, env, x0; dt = 0.01, tf = 30.0)
    J = veh.mp.J
    w(x) = SVector(x[11], x[12], x[13])
    H(x) = qmat(SVector(x[7], x[8], x[9], x[10])) * (J * w(x))      # inertial axes
    T(x) = dot(w(x), J * w(x)) / 2
    @test maximum(x -> norm(H(x) - H(x0)) / norm(H(x0)), tr.x) < 1e-8
    @test maximum(x -> abs(T(x) / T(x0) - 1), tr.x) < 1e-8
end

@testset "RK4 is fourth order" begin
    env = Environment(WGS84)
    veh = Brick()
    x0 = initial_state(env; alt = 9000.0, omega_n = SVector(60.0, 120.0, 180.0) * DEG)
    final(dt) = (x = simulate(veh, env, x0; dt = dt, tf = 2.0).x[end];
                 SVector(x[7], x[8], x[9], x[10], x[11], x[12], x[13]))   # position is at round-off
    ref = final(0.0005)
    err = [norm(final(dt) - ref) for dt in (0.04, 0.02, 0.01)]
    orders = log2.(err[1:end-1] ./ err[2:end])
    @test all(o -> 3.8 < o < 4.2, orders)
end

function run_steps(veh, env, x, n)
    for k in 1:n
        x = step_rk4(veh, env, x, nothing, 0.01 * (k - 1), 0.01)
    end
    x
end

@testset "no allocation per step" begin
    for n in (1, 3, 5, 8)
        c = atmos_case(n)
        run_steps(c.vehicle, c.env, c.x0, 2)
        @test @allocated(run_steps(c.vehicle, c.env, c.x0, 1000)) == 0
    end
end
