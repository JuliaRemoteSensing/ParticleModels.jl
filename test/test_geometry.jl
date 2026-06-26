@testset "analytic geometry" begin
    @test volume(Sphere(2.0)) ≈ 4 / 3 * pi * 8
    @test volume(Spheroid(2.0, 1.0)) ≈ 4 / 3 * pi * 4
    @test volume(Ellipsoid(1.0, 2.0, 3.0)) ≈ 8pi
    @test volume(Cylinder(1.0, 2.0)) ≈ 2pi
    @test volume(HexagonalPrism(1.0, 2.0)) ≈ 3 * sqrt(3)

    @test contains(Sphere(1.0), 0.0, 0.0, 0.0)
    @test !contains(Sphere(1.0), 1.1, 0.0, 0.0)
    @test contains(Spheroid(2.0, 1.0), 1.5, 0.0, 0.0)
    @test !contains(Spheroid(2.0, 1.0), 0.0, 0.0, 1.2)
    @test contains(Cylinder(1.0, 2.0), 0.8, 0.0, 0.9)
    @test !contains(Cylinder(1.0, 2.0), 0.8, 0.0, 1.1)
    @test contains(HexagonalPrism(1.0, 2.0), 0.0, 0.0, 0.0)

    @test equivalent_radius(Sphere(1.25)) ≈ 1.25
    @test aspect_ratio(Spheroid(2.0, 1.0)) ≈ 0.5

    points = surface_points(Sphere(1.0); ntheta=8, nphi=16)
    normals = normal_vectors(Sphere(1.0); ntheta=8, nphi=16)
    @test length(points) == 9 * 16
    @test length(normals) == length(points)
    @test all(isapprox(sqrt(sum(abs2, n)), 1; atol=1e-12) for n in normals)

    mesh = to_mesh(Ellipsoid(1.0, 1.2, 0.8); resolution=:low)
    @test !isempty(mesh.vertices)
    @test !isempty(mesh.faces)

    scaled = rescale(Sphere(1.0), 2.0)
    @test volume(scaled) ≈ 8 * volume(Sphere(1.0))

    moved = translate(Sphere(1.0), (2.0, 0.0, 0.0))
    @test contains(moved, 2.0, 0.0, 0.0)
    @test !contains(moved, 0.0, 0.0, 0.0)
end
