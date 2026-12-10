@testset "particle ensemble / discrete random media" begin
    p1 = Particle(Sphere(0.3), HomogeneousMedium(ice_permittivity()))
    p2 = Particle(Spheroid(0.25, 0.4), HomogeneousMedium(water_permittivity()))
    ens = ParticleEnsemble([p1, p2], [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)];
        rotations=[(0.0, 0.0, 0.0), (0.3, 0.6, -0.2)])
    @test length(ens) == 2
    @test is_non_overlapping(ens)
    @test minimum_gap(ens) ≈ 1.0 - 0.3 - 0.4
    @test volume(ens) ≈ volume(p1.shape) + volume(p2.shape)
    @test 0.0 < volume_fraction(ens) < 1.0
    @test !isempty(to_mesh(ens; resolution=:low).faces)

    # Sphere-packing convenience constructor (DiscreteRandomMediaGen.jl / MSTM format)
    ens_pack = ParticleEnsemble([0.2, 0.25, 0.2],
        [(0.0, 0.0, 0.0), (0.5, 0.0, 0.0), (0.0, 0.5, 0.0)],
        HomogeneousMedium(2.25 + 0.01im))
    @test length(ens_pack) == 3
    @test is_non_overlapping(ens_pack)
    @test minimum_gap(ens_pack) ≈ 0.05

    # Overlapping detection + tol validation
    ens_ov = ParticleEnsemble([0.3, 0.3], [(0.0, 0.0, 0.0), (0.4, 0.0, 0.0)],
        HomogeneousMedium(2.25 + 0.01im))
    @test !is_non_overlapping(ens_ov)
    @test minimum_gap(ens_ov) < 0.0
    @test_throws ArgumentError is_non_overlapping(ens_ov; tol=NaN)
    @test_throws ArgumentError is_non_overlapping(ens_ov; tol=1.0)

    # Tight bounding_box & volume_fraction for slender cylinder (not circumsphere-inflated!)
    ens_cyl = ParticleEnsemble([Particle(Cylinder(0.1, 10.0), HomogeneousMedium(2.25 + 0.01im))],
        [(0.0, 0.0, 0.0)])
    @test isapprox(volume_fraction(ens_cyl), π / 4; rtol=1e-12)

    @test_throws ArgumentError ParticleEnsemble(Particle[], NTuple{3,Float64}[])
    @test_throws ArgumentError ParticleEnsemble([p1], [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)])
end
