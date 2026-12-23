using Test
using Hifi6DOF
using Hifi6DOF: mass_state, motor_state

@testset "Prometheus rocket" begin
    p = prometheus()
    v = p.vehicle
    tb = 4.897

    # printed by the RocketPy notebook: 20.648 kg loaded, 16.911 kg dry, CM 0.733 m at launch,
    # dry CM 0.120 m behind the airframe's 0.9549 m, inertia 6.008 kg m^2
    m0, s0, _, _ = mass_state(v, 0.0)
    m1, s1, jx, jt = mass_state(v, tb)
    @test m0 ≈ 20.648 atol = 1e-3
    @test m1 ≈ 16.911 atol = 1e-3
    @test s0 ≈ 0.733 atol = 1e-3
    @test s1 ≈ 0.9549 - 0.120 atol = 1e-3
    @test jx ≈ 0.05 atol = 1e-9
    @test jt ≈ 6.008 atol = 2e-3

    @test total_impulse(v) ≈ 7579.08 atol = 0.05
    @test motor_state(v, tb)[2] == 0

    @test static_margin(v, 0.0) ≈ 1.042 atol = 0.005
    @test static_margin(v, tb) ≈ 1.768 atol = 0.005
    @test static_margin(v, tb, 0.95) ≈ 1.886 atol = 0.005     # notebook's maximum

    r = fly_rocket(p)
    @test r.exit_speed ≈ 25.26 atol = 0.5
    @test r.t_exit ≈ 0.385 atol = 0.02
    @test 0.85 < r.max_mach < 1.0
    @test abs(fly_rocket(p; dt = 0.0025).apogee - r.apogee) < 0.5      # step size converged

    # Vertical, no drag, round non-rotating Earth: rocket equation, then energy conservation
    q = prometheus(drag = 0.0, atmosphere = :us76, d_inclination = 10DEG)
    env = Environment(ROUND_FIXED)
    n = fly_rocket((vehicle = q.vehicle, env = env, launch = q.launch))
    mu = ROUND_FIXED.mu
    r0 = ROUND_FIXED.a + q.launch.alt
    c = total_impulse(q.vehicle) / 3.737
    vb = c * log(m0 / m1) - mu / (r0 + n.burnout_height / 3)^2 * tb
    @test n.burnout_speed ≈ vb atol = 0.1
    rb = r0 + n.burnout_height
    ha = 1 / (1 / rb - n.burnout_speed^2 / (2mu)) - r0
    @test n.apogee ≈ ha atol = 0.2

    # hot day is thinner air, and a baro altimeter reads low in it
    @test rocket_air(v, 1401.0).rho < 0.93 * atmosphere(1401.0).rho
    @test baro_height(86444.0) ≈ 1319.7 atol = 1.0           # first TeleMetrum sample
    @test baro_height(atmosphere(4000.0).p) ≈ 4000.0 atol = 0.5

    # no allocation in a step or a whole run
    x = rocket_trajectory(p).x[10]
    stepalloc(v, e, x) = @allocated step_rk4(v, e, x, nothing, 1.0, 0.01)
    runalloc(p) = @allocated fly_rocket(p)
    stepalloc(v, p.env, x); runalloc(p)
    @test stepalloc(v, p.env, x) == 0
    @test runalloc(p) == 0
end
