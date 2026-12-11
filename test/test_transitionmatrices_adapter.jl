@testset "transition matrices adapter" begin
    p = Particle(Spheroid(1.0e-3, 0.6e-3), HomogeneousMedium(3.0 - 0.1im))
    input = to_transition_matrices(p; frequency=10e9, temperature=273.15)
    @test input.shape.kind == :spheroid
    @test input.shape.a == 1.0e-3
    @test input.shape.c == 0.6e-3
    @test input.epsilon == 3.0 - 0.1im
    @test input.refractive_index ≈ epsilon_to_refractive_index(3.0 - 0.1im)

    rough = Particle(RandomHarmonicParticle(1.0; sigma=0.05, lmax=3, seed=1),
        HomogeneousMedium(2.0 + 0im))
    rough_input = to_transition_matrices(rough)
    @test rough_input.shape.kind == :star_shaped
    @test !isempty(rough_input.shape.surface_points)

    aggregate = Particle(SnowAggregate(; monomer_count=3, seed=2),
        HomogeneousMedium(2.0 + 0im))
    aggregate_input = to_transition_matrices(aggregate)
    @test aggregate_input.shape.kind == :mesh
    @test !isempty(aggregate_input.shape.mesh.faces)

    rosette = Particle(BulletRosette(; arm_count=4), HomogeneousMedium(2.1 + 0im))
    rosette_input = to_transition_matrices(rosette)
    @test rosette_input.shape.kind == :mesh
    @test rosette_input.shape.model == :bullet_rosette

    voronoi = Particle(VoronoiIrregularAggregate(; cell_count=4,
        boundary_seed_count=12), HomogeneousMedium(2.1 + 0im))
    voronoi_input = to_transition_matrices(voronoi)
    @test voronoi_input.shape.kind == :mesh
    @test voronoi_input.shape.model == :voronoi_irregular_aggregate

    bip = Particle(Bipyramid(4, 1.0, 1.0 / sqrt(2.0)), HomogeneousMedium(2.0 + 0im))
    bip_input = to_transition_matrices(bip)
    @test bip_input.shape.kind == :mesh
    @test bip_input.shape.model == :bipyramid
    @test length(bip_input.shape.mesh.faces) == 8

    drx = Particle(Droxtal(6, 0.8, 0.45, 0.0, 0.75), HomogeneousMedium(2.0 + 0im))
    drx_input = to_transition_matrices(drx)
    @test drx_input.shape.kind == :mesh
    @test drx_input.shape.model == :droxtal
    @test !isempty(drx_input.shape.mesh.faces)
end
