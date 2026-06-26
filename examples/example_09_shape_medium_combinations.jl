using ParticleModels

const OUT = joinpath(@__DIR__, "output", "shape_medium_combinations")
mkpath(OUT)

ice = ConstantPermittivity(3.17 - 0.003im)
water = ConstantPermittivity(80.0 - 8.0im)
air = ConstantPermittivity(1.0006 + 0im)
wet = ConstantPermittivity(12.0 - 1.2im)

cases = [
    (
        "01_sphere_core_shell",
        Sphere(1.0),
        CoreShellMedium(water, ice; core_radius=0.42),
        0.14,
        "Sphere + water core / ice shell",
    ),
    (
        "02_hexagonal_prism_layered",
        HexagonalPrism(0.9, 1.3),
        LayeredMedium([0.28, 0.62, 1.2], [air, ice, wet]),
        0.14,
        "Hexagonal prism + layered medium",
    ),
    (
        "03_gaussian_random_sphere_gradient",
        GaussianRandomSphere(1.0; sigma=0.18, correlation_angle=pi / 7,
            lmax=10, seed=7, normalize_volume=true),
        RadialGradientMedium(water, ice; radius=1.0, power=1.4),
        0.16,
        "Gaussian random sphere + radial gradient",
    ),
    (
        "04_koch_inclusion_medium",
        KochIrregularParticle(1.0; generation=2, displacement_ratio=0.28,
            randomized=true, seed=9, normalize_volume=true),
        InclusionMedium(ice, [
            SphericalInclusion((0.25, 0.12, 0.05), 0.22, water),
            SphericalInclusion((-0.25, -0.18, 0.10), 0.18, air),
            SphericalInclusion((0.05, -0.32, -0.12), 0.16, wet),
        ]),
        0.12,
        "Koch irregular particle + inclusions",
    ),
]

for (name, shape, medium, dx, title) in cases
    particle = Particle(shape, medium; metadata=Dict(:name => title))
    plot_particle3d(joinpath(OUT, "$(name)_surface.svg"), particle;
        resolution=:medium, title="$(title): surface")
    grid = voxelize(particle; dx=dx, frequency=10e9, temperature=263.15)
    plot_voxels3d(joinpath(OUT, "$(name)_medium_cutaway.svg"), grid;
        cutaway=true, cut_axis=:x, cut_position=0.05, title="$(title): medium cutaway")
    println(title, ": voxels=", count(grid.mask), " grid=", size(grid.mask))
end

println("Wrote shape-medium combination gallery to $OUT")
