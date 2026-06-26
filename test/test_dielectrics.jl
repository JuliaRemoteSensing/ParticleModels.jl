@testset "dielectrics" begin
    model = ConstantPermittivity(3.2 - 0.1im)
    @test epsilon(model, 10e9, 273.15) == 3.2 - 0.1im

    m = 1.5 + 0.02im
    eps = refractive_index_to_epsilon(m)
    @test epsilon_to_refractive_index(eps) ≈ m
    @test loss_tangent(3.0 - 0.3im) ≈ 0.1
    @test complex_permittivity(3.0, -0.1) == 3.0 - 0.1im
end
