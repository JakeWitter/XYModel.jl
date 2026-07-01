using Test
using XYModel

@testset "energy" begin
    @test energy(zeros(3, 3)) ≈ -18.0
    @test energy(ones(5, 5)) ≈ -50.0
    @test energy([0 π; 0 π]) ≈ 0.0
    @test energy([0 π; π 0]) ≈ 8.0
end

@testset "neighbours" begin
    @test Set(neighbours(CartesianIndex(1, 1), (5, 5))) == Set([CartesianIndex(1, 2), CartesianIndex(2, 1), CartesianIndex(1, 5), CartesianIndex(5, 1)])
    @test Set(neighbours(CartesianIndex(3, 6), (3, 6))) == Set([CartesianIndex(1, 6), CartesianIndex(2, 6), CartesianIndex(3, 5), CartesianIndex(3, 1)])
end

@testset "fix" begin
    @test XYModel.fix(0, 5) == 5
    @test XYModel.fix(6, 5) == 1
    @test XYModel.fix(CartesianIndex(0, 3), (5, 5)) == CartesianIndex(5, 3)
end

@testset "model" begin
    m1, _, r_heights = model((4, 4), n_steps=3, show_progress=false, initial_cond="c")
    @test size(m1) == (3, 4, 4)
    @test size(r_heights) == (3,)
    @test m1[1, 1, 1] == m1[1, 1, 2] == m1[1, 3, 4]

    m2, p_changes, _ = model((5, 5), n_steps=10, subsample=2, show_progress=false)
    @test size(m2) == (5, 5, 5)
    @test size(p_changes) == (5,)

    returned = model((5, 5), n_steps=1000, desired_rate=1.0, show_progress=false,
        width_change=1.0, return_if_clamped=true
    )
    @test returned == 1
end
