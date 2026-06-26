@testset "voxelization" begin
    shape = Sphere(1.0)
    exact = volume(shape)
    coarse = voxelize(shape; dx=0.4)
    medium = voxelize(shape; dx=0.2)
    fine = voxelize(shape; dx=0.1)

    coarse_volume = count(coarse.mask) * coarse.dx^3
    medium_volume = count(medium.mask) * medium.dx^3
    fine_volume = count(fine.mask) * fine.dx^3
    @test abs(medium_volume - exact) < abs(coarse_volume - exact)
    @test abs(fine_volume - exact) < abs(medium_volume - exact)

    p = Particle(shape, HomogeneousMedium(4.0 - 0.2im))
    grid = voxelize(p; dx=0.25, frequency=10e9, temperature=273.15)
    @test size(grid.epsilon) == size(grid.mask)
    @test all(grid.epsilon[grid.mask] .== 4.0 - 0.2im)
    @test voxel_permittivity(p; dx=0.25, frequency=10e9, temperature=273.15) == grid.epsilon
end
