using Test, Hifi6DOF, StaticArrays, Random, Statistics

@testset "Monte Carlo" begin
    env = Environment(WGS84)
    x0 = initial_state(env; alt = 3000.0)
    # Drop a sphere with random drag for 5 s and return its height.
    drop = function (rng, i)
        tr = simulate(Cannonball(0.1 + 0.02 * randn(rng)), env, x0; dt = 0.05, tf = 5.0, save_every = 100)
        tr.fc[end].alt
    end
    a = monte_carlo(drop, 200; seed = 7, ntasks = 1)
    b = monte_carlo(drop, 200; seed = 7, ntasks = 8)
    @test a == b                                    # same bits for any task count
    # and with real threads, whatever this process was started with
    code = """using Hifi6DOF, Random; Threads.nthreads() == 4 || exit(3)
              f(rng, i) = (s = sum(randn(rng) for _ in 1:2000 + 50 * (i % 7)); yield(); s)
              exit(monte_carlo(f, 3000; seed = 5) == [f(run_rng(5, i), i) for i in 1:3000] ? 0 : 1)"""
    @test success(`$(Base.julia_cmd()) -t 4 --project=$(dirname(@__DIR__)) -e $code`)
    @test a[37] == drop(run_rng(7, 37), 37)         # one run replayed alone
    @test a != monte_carlo(drop, 200; seed = 8)
    @test allunique(a)

    z = monte_carlo((rng, i) -> randn(rng), 100_000; seed = 3)
    s = summarize(z)
    @test abs(s.mean) < 4 * s.stderr
    @test isapprox(s.std, 1; atol = 0.02)
    @test isapprox(s.p95, 1.645; atol = 0.03)
    @test isapprox(percentile_of(z, 0.0), 50; atol = 1)
end
