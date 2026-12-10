@testset "precipitation hydrometeor shapes" begin
    # Beard-Chuang equilibrium raindrop: small drop is spherical, 5 mm drop is flattened at bottom
    drop_small = BeardChuangRaindrop(0.2e-3)
    @test radius_at(drop_small, 0.0) ≈ 0.2e-3
    @test radius_at(drop_small, π) ≈ 0.2e-3

    drop_5mm = BeardChuangRaindrop(2.5e-3)
    @test drop_5mm.diameter_mm ≈ 5.0
    @test radius_at(drop_5mm, π / 2) > radius_at(drop_5mm, 0.0)
    @test radius_at(drop_5mm, 0.0) > radius_at(drop_5mm, π) # rounded top (+z) > flattened bottom (-z)
    @test contains(drop_5mm, 0.0, 0.0, 0.0)
    @test !contains(drop_5mm, 0.0, 0.0, 3.0e-3)
    @test isapprox(volume(drop_5mm), (4 / 3) * π * (2.5e-3)^3; rtol=0.05)
    @test surface_area(drop_5mm) > 4π * (2.5e-3)^2 * 0.95
    @test !isempty(to_mesh(drop_5mm; resolution=:low).faces)

    # Conical graupel: exact volume & surface area + containment
    gr = ConicalGraupel(1.0, 2.5)
    @test gr.cone_height ≈ 1.5
    @test volume(gr) ≈ (2 / 3) * π * 1.0^3 + (1 / 3) * π * 1.0^2 * 1.5
    @test surface_area(gr) ≈ 2π + π * hypot(1.0, 1.5)
    @test contains(gr, 0.0, 0.0, -0.9)
    @test contains(gr, 0.0, 0.0, 1.4)
    @test !contains(gr, 0.0, 0.0, 1.6)
    @test !isempty(to_mesh(gr; resolution=:low).faces)

    @test_throws ArgumentError ConicalGraupel(1.0, 0.8)
    @test_throws ArgumentError BeardChuangRaindrop(5.0e-3)
end
