using ParticleModels

const OUT = joinpath(@__DIR__, "output", "feature_gallery")
mkpath(OUT)

function write_adapter_svg(path, input)
    mkpath(dirname(path))
    lines = [
        "to_transition_matrices",
        "shape kind: $(input.shape.kind)",
        "epsilon: $(round(input.epsilon; digits=5))",
        "m: $(round(input.refractive_index; digits=5))",
        "approximation: $(input.approximation)",
    ]
    open(path, "w") do io
        println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
        println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"620\" height=\"230\" viewBox=\"0 0 620 230\">")
        println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
        println(io, "<rect x=\"24\" y=\"28\" width=\"230\" height=\"126\" fill=\"#e9f5f2\" stroke=\"#2a9d8f\"/>")
        println(io, "<rect x=\"366\" y=\"28\" width=\"230\" height=\"126\" fill=\"#fff4df\" stroke=\"#e9c46a\"/>")
        println(io, "<path d=\"M 268 91 L 350 91\" stroke=\"#264653\" stroke-width=\"3\" marker-end=\"url(#arrow)\"/>")
        println(io, "<defs><marker id=\"arrow\" markerWidth=\"10\" markerHeight=\"10\" refX=\"7\" refY=\"3\" orient=\"auto\"><path d=\"M0,0 L0,6 L8,3 z\" fill=\"#264653\"/></marker></defs>")
        println(io, "<text x=\"44\" y=\"62\" font-family=\"Arial, sans-serif\" font-size=\"15\" font-weight=\"bold\">Particle</text>")
        println(io, "<text x=\"44\" y=\"90\" font-family=\"Arial, sans-serif\" font-size=\"13\">shape + medium</text>")
        println(io, "<text x=\"44\" y=\"118\" font-family=\"Arial, sans-serif\" font-size=\"13\">geometry API + epsilon_at</text>")
        println(io, "<text x=\"386\" y=\"58\" font-family=\"Arial, sans-serif\" font-size=\"15\" font-weight=\"bold\">Solver input</text>")
        y = 84
        for line in lines[2:end]
            println(io, "<text x=\"386\" y=\"$y\" font-family=\"Arial, sans-serif\" font-size=\"12\">$(line)</text>")
            y += 20
        end
        println(io, "<text x=\"216\" y=\"196\" font-family=\"Arial, sans-serif\" font-size=\"13\">$(lines[1])</text>")
        println(io, "</svg>")
    end
    return path
end

shapes = [
    "01_shape_sphere.svg" => Sphere(1.0),
    "02_shape_spheroid.svg" => Spheroid(1.0, 0.62),
    "03_shape_ellipsoid.svg" => Ellipsoid(1.0, 0.72, 0.48),
    "04_shape_cylinder.svg" => Cylinder(0.68, 1.45),
    "05_shape_hexagonal_prism.svg" => HexagonalPrism(0.82, 1.35),
]

for (filename, shape) in shapes
    plot_particle(joinpath(OUT, filename), shape; n=150, pixel_size=3)
end

plot_surface_mesh(joinpath(OUT, "06_surface_mesh_ellipsoid.svg"),
    Ellipsoid(1.0, 0.72, 0.48); resolution=:low, plane=:xy, title="Ellipsoid mesh projection")

plot_particle(joinpath(OUT, "07_transform_scaled_translated_sphere.svg"),
    translate(rescale(Sphere(0.55), 1.25), (0.35, -0.18, 0.0));
    n=150, extent=1.35, pixel_size=3, title="Scaled and translated sphere")

theta = pi / 5
rotation_y = [
    cos(theta) 0.0 sin(theta)
    0.0 1.0 0.0
    -sin(theta) 0.0 cos(theta)
]
plot_particle(joinpath(OUT, "08_transform_rotated_cylinder.svg"),
    rotate(Cylinder(0.38, 1.65), rotation_y);
    n=150, extent=1.05, pixel_size=3, title="Rotated cylinder")

medium = HomogeneousMedium(ConstantPermittivity(3.17 - 0.003im))
particle = Particle(Ellipsoid(1.0, 0.72, 0.48), medium;
    metadata=Dict(:name => "homogeneous ice ellipsoid"))
plot_particle(joinpath(OUT, "09_particle_homogeneous_medium.svg"),
    particle; n=150, pixel_size=3, title="Homogeneous medium particle")

grid = voxelize(particle; dx=0.08, frequency=10e9, temperature=263.15)
plot_voxels(joinpath(OUT, "10_voxelized_particle_xy.svg"),
    grid; plane=:xy, pixel_size=5, title="Voxelized particle xy slice")

plot_dielectric(joinpath(OUT, "11_dielectric_constant_permittivity.svg"),
    ConstantPermittivity(3.17 - 0.003im);
    title="ConstantPermittivity")

tm_input = to_transition_matrices(particle; frequency=10e9, temperature=263.15)
write_adapter_svg(joinpath(OUT, "12_transition_matrices_adapter.svg"), tm_input)

println("Wrote feature gallery to $OUT")
