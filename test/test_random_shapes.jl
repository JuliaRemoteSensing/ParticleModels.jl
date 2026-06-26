@testset "Gaussian random sphere" begin
    a = GaussianRandomSphere(1.0; sigma=0.15, correlation_angle=pi / 6,
        lmax=8, seed=11, normalize_volume=true)
    b = GaussianRandomSphere(1.0; sigma=0.15, correlation_angle=pi / 6,
        lmax=8, seed=11, normalize_volume=true)
    c = GaussianRandomSphere(1.0; sigma=0.15, correlation_angle=pi / 6,
        lmax=8, seed=12, normalize_volume=true)

    @test radius_at(a, pi / 3, pi / 5) == radius_at(b, pi / 3, pi / 5)
    @test radius_at(a, pi / 3, pi / 5) != radius_at(c, pi / 3, pi / 5)
    @test isapprox(volume(a), 4 / 3 * pi; rtol=1e-12)
    @test contains(a, 0.0, 0.0, 0.0)

    mesh = to_mesh(a; resolution=:low)
    @test !isempty(mesh.vertices)
    @test !isempty(mesh.faces)
    @test surface_area(a) > 0

    harmonic = RandomHarmonicParticle(1.0; sigma=0.12, lmax=5, seed=3)
    @test contains(harmonic, 0.0, 0.0, 0.0)
    @test !isempty(to_mesh(harmonic; resolution=:low).faces)

    rough_spheroid = RoughSpheroid(1.0, 0.6; sigma=0.08, lmax=5, seed=4)
    @test contains(rough_spheroid, 0.0, 0.0, 0.0)
    @test volume(rough_spheroid) > 0

    rough_prism = RoughHexagonalPrism(1.0, 0.8; sigma=0.08, lmax=5, seed=5)
    @test contains(rough_prism, 0.0, 0.0, 0.0)
    @test surface_area(rough_prism) > 0
end
