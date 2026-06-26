using ParticleModels

shape = Ellipsoid(1.0, 0.8, 0.5)
particle = Particle(shape, HomogeneousMedium(3.17 - 0.003im))
grid = voxelize(particle; dx=0.1, frequency=10e9, temperature=263.15)

println("Voxel grid size: ", size(grid.mask))
println("Occupied voxels: ", count(grid.mask))
println("Binary/Gaussian random media are planned for Milestone 5.")
