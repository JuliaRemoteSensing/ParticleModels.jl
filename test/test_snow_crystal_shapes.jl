@testset "snow crystal and polyhedral shapes" begin
    pyramid = SquarePyramid(1.0, 1.2)
    @test volume(pyramid) ≈ 0.4
    @test contains(pyramid, 0.0, 0.0, 0.0)
    @test !contains(pyramid, 0.6, 0.6, 0.0)
    @test length(to_mesh(pyramid).faces) == 6

    stack = PyramidStackParticle(; pyramid_count=5, seed=33)
    @test volume(stack) > 0
    @test !isempty(to_mesh(stack; resolution=:low).faces)

    rosette = BulletRosette(; directions=[(0.0, 0.0, 1.0)], length=1.0,
        radius=0.12)
    @test contains(rosette, 0.0, 0.0, 0.5)
    @test !contains(rosette, 0.5, 0.5, 0.5)
    @test volume(rosette) > 0

    sector = SectorSnowflake(1.0; inner_radius=0.2, thickness=0.08)
    @test contains(sector, 0.7, 0.0, 0.0)
    @test !contains(sector, 0.7cos(pi / 6), 0.7sin(pi / 6), 0.0)
    @test !isempty(to_mesh(sector; resolution=:low).faces)

    dendrite = DendriteSnowflake(1.0; thickness=0.05)
    @test contains(dendrite, 0.8, 0.0, 0.0)
    @test volume(dendrite) > 0

    voronoi = VoronoiIrregularAggregate(; cell_count=5, boundary_seed_count=16,
        seed=44)
    @test contains(voronoi, voronoi.seed_points[1]...)
    @test volume(voronoi) > 0
    @test !isempty(to_mesh(voronoi; resolution=:low).faces)
end
