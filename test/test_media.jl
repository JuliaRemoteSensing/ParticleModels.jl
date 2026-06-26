@testset "media" begin
    medium = HomogeneousMedium(ConstantPermittivity(2.5 - 0.05im))
    @test epsilon(medium, 1e9, 260.0) == 2.5 - 0.05im
    @test epsilon_at(medium, 0.0, 0.0, 0.0, 1e9, 260.0) == 2.5 - 0.05im
    @test epsilon_at(medium, 10.0, -5.0, 2.0, 1e9, 260.0) == 2.5 - 0.05im

    p = Particle(Sphere(1.0), medium; metadata=Dict(:name => "test"))
    @test p.shape isa Sphere
    @test p.medium === medium
    @test p.metadata[:name] == "test"

    core_shell = CoreShellMedium(5.0 - 0.2im, 2.0 + 0im; core_radius=0.4)
    @test epsilon_at(core_shell, 0.0, 0.0, 0.0, 1e9, 260.0) == 5.0 - 0.2im
    @test epsilon_at(core_shell, 0.6, 0.0, 0.0, 1e9, 260.0) == 2.0 + 0im

    layered = LayeredMedium([0.3, 0.7, 1.0], [5.0 - 0.2im, 3.0 - 0.1im, 1.5 + 0im])
    @test epsilon_at(layered, 0.2, 0.0, 0.0, 1e9, 260.0) == 5.0 - 0.2im
    @test epsilon_at(layered, 0.5, 0.0, 0.0, 1e9, 260.0) == 3.0 - 0.1im

    gradient = RadialGradientMedium(5.0 + 0im, 1.0 + 0im; radius=1.0)
    @test epsilon_at(gradient, 0.0, 0.0, 0.0, 1e9, 260.0) == 5.0 + 0im
    @test epsilon_at(gradient, 1.0, 0.0, 0.0, 1e9, 260.0) == 1.0 + 0im

    inclusion = InclusionMedium(1.2 + 0im, [
        SphericalInclusion((0.2, 0.0, 0.0), 0.2, 6.0 - 0.3im),
    ])
    @test epsilon_at(inclusion, 0.2, 0.0, 0.0, 1e9, 260.0) == 6.0 - 0.3im
    @test epsilon_at(inclusion, -0.5, 0.0, 0.0, 1e9, 260.0) == 1.2 + 0im
end
