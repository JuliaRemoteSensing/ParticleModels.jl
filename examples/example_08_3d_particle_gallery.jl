using ParticleModels

const OUT = joinpath(@__DIR__, "output", "3d_particle_gallery")
mkpath(OUT)

shape_specs = [
    ("01_sphere_3d.svg", Sphere(1.0), "Sphere"),
    ("02_spheroid_3d.svg", Spheroid(1.0, 0.62), "Spheroid"),
    ("03_ellipsoid_3d.svg", Ellipsoid(1.0, 0.72, 0.48), "Ellipsoid"),
    ("04_cylinder_3d.svg", Cylinder(0.68, 1.45), "Cylinder"),
    ("05_hexagonal_prism_3d.svg", HexagonalPrism(0.82, 1.35), "Hexagonal prism"),
]

for (filename, shape, title) in shape_specs
    plot_particle3d(joinpath(OUT, filename), shape; resolution=:medium, title=title)
end

plot_particle3d(joinpath(OUT, "06_scaled_translated_sphere_3d.svg"),
    translate(rescale(Sphere(0.55), 1.25), (0.35, -0.18, 0.0));
    resolution=:medium, title="Scaled and translated sphere")

theta = pi / 5
rotation_y = [
    cos(theta) 0.0 sin(theta)
    0.0 1.0 0.0
    -sin(theta) 0.0 cos(theta)
]
plot_particle3d(joinpath(OUT, "07_rotated_cylinder_3d.svg"),
    rotate(Cylinder(0.38, 1.65), rotation_y);
    resolution=:medium, title="Rotated cylinder")

medium = HomogeneousMedium(ConstantPermittivity(3.17 - 0.003im))
particle = Particle(Ellipsoid(1.0, 0.72, 0.48), medium;
    metadata=Dict(:name => "homogeneous ice ellipsoid"))
plot_particle3d(joinpath(OUT, "08_homogeneous_particle_3d.svg"),
    particle; resolution=:medium, title="Homogeneous ice ellipsoid")

grid = voxelize(particle; dx=0.12, frequency=10e9, temperature=263.15)
plot_voxels3d(joinpath(OUT, "09_voxelized_particle_3d.svg"),
    grid; title="Voxelized homogeneous ellipsoid")

for generation in 0:3
    koch = KochIrregularParticle(1.0; generation=generation, displacement_ratio=0.28,
        normalize_volume=false)
    plot_particle3d(joinpath(OUT, "10_koch_generation_$(generation)_3d.svg"),
        koch; title="Koch irregular particle generation $generation",
        base_color=(173, 119, 79), stroke_color="#4f2f21", stroke_width=0.32)
end

koch_random = KochIrregularParticle(1.0; generation=3, displacement_ratio=0.30,
    randomized=true, seed=42, normalize_volume=true)
plot_particle3d(joinpath(OUT, "14_koch_generation_3_randomized_3d.svg"),
    koch_random; title="Randomized Koch irregular particle generation 3",
    base_color=(162, 104, 79), stroke_color="#4f2f21", stroke_width=0.30)

export_obj(joinpath(OUT, "koch_generation_3_randomized.obj"), koch_random)
export_stl(joinpath(OUT, "koch_generation_3_randomized.stl"), koch_random)
export_vtk(joinpath(OUT, "koch_generation_3_randomized.vtk"), koch_random)

println("Wrote 3D particle gallery to $OUT")
