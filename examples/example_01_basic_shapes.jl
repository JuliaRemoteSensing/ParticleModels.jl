using ParticleModels

const OUT = joinpath(@__DIR__, "output", "basic_shapes")
mkpath(OUT)

shapes = [
    "sphere" => Sphere(1.0),
    "spheroid" => Spheroid(1.0, 0.6),
    "ellipsoid" => Ellipsoid(1.0, 0.8, 0.5),
    "cylinder" => Cylinder(0.7, 1.4),
    "hexagonal_prism" => HexagonalPrism(0.8, 1.2),
]

for (name, shape) in shapes
    println(rpad(name, 18), " volume = ", volume(shape), " equivalent_radius = ",
        equivalent_radius(shape))
    export_obj(joinpath(OUT, "$name.obj"), shape; resolution=:low)
end

println("Wrote OBJ meshes to $OUT")
