@testset "fractal Koch shapes" begin
    counts = [length(to_mesh(KochIrregularParticle(1.0; generation=g)).faces) for g in 0:3]
    @test counts == [4, 24, 144, 864]

    a = to_mesh(KochIrregularParticle(1.0; generation=2, randomized=true, seed=7))
    b = to_mesh(KochIrregularParticle(1.0; generation=2, randomized=true, seed=7))
    c = to_mesh(KochIrregularParticle(1.0; generation=2, randomized=true, seed=8))
    @test a.vertices == b.vertices
    @test a.vertices != c.vertices

    shape = KochIrregularParticle(1.0; generation=1, displacement_ratio=0.25)
    @test volume(shape) > 0
    @test surface_area(shape) > 0
    @test contains(shape, 0.0, 0.0, 0.0)
end
