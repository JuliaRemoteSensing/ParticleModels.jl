@testset "visualization" begin
    temp = mktempdir()
    shape = Ellipsoid(1.0, 0.8, 0.5)
    particle = Particle(shape, HomogeneousMedium(3.0 - 0.1im))
    grid = voxelize(particle; dx=0.25)

    files = [
        plot_particle(joinpath(temp, "shape.svg"), shape; n=24, pixel_size=2),
        plot_particle(joinpath(temp, "particle.svg"), particle; n=24, pixel_size=2),
        plot_voxels(joinpath(temp, "voxels.svg"), grid; pixel_size=2),
        plot_surface_mesh(joinpath(temp, "mesh.svg"), shape; resolution=:low),
        plot_surface_mesh3d(joinpath(temp, "mesh3d.svg"), shape; resolution=:low),
        plot_particle3d(joinpath(temp, "koch3d.svg"),
            KochIrregularParticle(1.0; generation=1)),
        plot_voxels3d(joinpath(temp, "voxels3d.svg"), grid),
        plot_dielectric(joinpath(temp, "dielectric.svg"), ConstantPermittivity(3.0 - 0.1im)),
    ]

    @test all(isfile, files)
    @test all(path -> occursin("<svg", read(path, String)), files)
end
