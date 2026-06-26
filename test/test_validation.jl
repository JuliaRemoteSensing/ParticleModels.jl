@testset "validation benchmarks" begin
    report = mesh_volume_error(Sphere(1.0); resolution=:high)
    @test report.reference ≈ 4 / 3 * pi
    @test report.relative_error < 0.02

    eps_particle = 4.0 + 0im
    result = rayleigh_sphere_benchmark(0.01, eps_particle; wavelength=1.0)
    x = 2pi * 0.01
    contrast = (eps_particle - 1) / (eps_particle + 2)
    @test result.size_parameter ≈ x
    @test result.q_sca ≈ 8 / 3 * x^4 * abs2(contrast)
    @test result.q_abs == 0

    particle = Particle(Sphere(0.01), HomogeneousMedium(eps_particle))
    @test rayleigh_sphere_benchmark(particle; wavelength=1.0).q_sca ≈
          result.q_sca

    endpoints = mixing_endpoint_validation(LooyengaMixing(),
        [1.0 + 0im, 4.0 + 0.1im])
    @test all(e.relative_error < 1e-12 for e in endpoints)

    @test_throws ArgumentError to_transition_matrices_shape(particle)
end
