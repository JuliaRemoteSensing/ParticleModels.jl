@testset "cirrus and aerosol analytic shapes" begin
    ch = ChebyshevParticle(1.0, 0.1, 4)
    @test radius_at(ch, 0.0) ≈ 1.1
    @test contains(ch, 0.0, 0.0, 1.05) && !contains(ch, 0.0, 0.0, 1.2)
    @test volume(ch) > 0 && surface_area(ch) > 0
    @test !isempty(to_mesh(ch; resolution=:low).faces)

    ss_sph = SuperSpheroid(1.0, 1.0, 1.0) # n=1 reduces to unit sphere
    @test isapprox(volume(ss_sph), (4 / 3) * π; rtol=1e-12)
    ss_oct = SuperSpheroid(1.0, 1.0, 2.0) # n=2 reduces to regular octahedron (V = 4/3)
    @test isapprox(volume(ss_oct), 4 / 3; rtol=1e-12)
    @test isfinite(radius_at(SuperSpheroid(1.0, 1.0, 0.0005), π / 4, π / 4))
    @test contains(ss_oct, 0.3, 0.3, 0.3) && !contains(ss_oct, 0.5, 0.5, 0.5)
    @test !isempty(to_mesh(ss_oct; resolution=:low).faces)

    bul = HexagonalBullet(0.5, 1.0, 0.4)
    a_hex = 1.5 * sqrt(3.0) * 0.5^2
    @test volume(bul) ≈ a_hex * (1.0 + 0.4 / 3.0)
    @test contains(bul, 0.0, 0.0, 0.85) && !contains(bul, 0.0, 0.0, 0.95)
    @test !isempty(to_mesh(bul).faces)

    hol = HollowHexagonalColumn(0.5, 2.0; cavity_depth=0.5)
    @test volume(hol) ≈ a_hex * (2.0 - (2 / 3) * 0.5)
    @test contains(hol, 0.0, 0.0, 0.0)
    @test !contains(hol, 0.0, 0.0, 0.9)  # strictly inside top hollow cavity
    @test contains(hol, 0.4, 0.0, 0.9)   # on cavity wall boundary
    @test contains(hol, 0.5, 0.0, 1.0)   # on outer rim boundary
    @test contains(hol, 0.45, 0.0, 0.9)  # solid outer wall near rim
    @test !isempty(to_mesh(hol).faces)

    # HexagonalPrism.contains agrees with regular hexagon (vertices at phi = k*pi/3)
    hp = HexagonalPrism(1.0, 2.0)
    @test contains(hp, 0.5, 0.86, 0.0)
    @test !contains(hp, 0.0, 0.9, 0.0)
    @test !contains(hp, 0.95, 0.2, 0.0)

    @test_throws ArgumentError ChebyshevParticle(1.0, 1.0, 2)
    @test_throws ArgumentError HollowHexagonalColumn(0.5, 1.0; cavity_depth=0.6)
end
