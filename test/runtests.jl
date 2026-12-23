using Test
@testset "hifi-6dof" begin
    for f in sort(filter(f -> startswith(f, "test_") && endswith(f, ".jl"), readdir(@__DIR__)))
        @testset "$f" begin
            include(joinpath(@__DIR__, f))
        end
    end
end
