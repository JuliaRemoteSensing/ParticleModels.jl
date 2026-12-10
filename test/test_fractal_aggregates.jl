@testset "fractal aggregates" begin
    agg = FractalAggregate(20, 0.1; fractal_dimension=1.8, prefactor=1.3, seed=42)
    pos = monomer_positions(agg)
    @test length(pos) == 20
    # Strict non-overlap check: d_ij >= 2*a*(1 - 1e-8)
    min_d = Inf
    for i in 1:20, j in (i + 1):20
        d = hypot(pos[i][1] - pos[j][1], pos[i][2] - pos[j][2], pos[i][3] - pos[j][3])
        d < min_d && (min_d = d)
    end
    @test min_d >= 2 * 0.1 * (1 - 1e-8)
    # Radius of gyration obeys N_s ≈ k_f (R_g / a)^D_f
    rg_target = 0.1 * (20 / 1.3)^(1 / 1.8)
    @test isapprox(radius_of_gyration(agg), rg_target; rtol=0.15)
    @test volume(agg) ≈ 20 * (4 / 3) * π * 0.1^3
    @test surface_area(agg) ≈ 20 * 4 * π * 0.1^2
    @test contains(agg, pos[1]...)
    @test !contains(agg, 10.0, 10.0, 10.0)
    @test !isempty(to_mesh(agg; resolution=:low).faces)
    @test to_transition_matrices(Particle(agg, HomogeneousMedium(2.5 - 0.5im))).shape.kind == :cluster

    @test_throws ArgumentError FractalAggregate(0, 0.1)
    @test_throws ArgumentError FractalAggregate(5, 0.1; fractal_dimension=3.5)
    @test length(monomer_positions(FractalAggregate(4, 0.1; seed=typemin(Int64)))) == 4
end
