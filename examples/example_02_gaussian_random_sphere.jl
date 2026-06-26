using ParticleModels

const OUT = joinpath(@__DIR__, "output", "gaussian_random_sphere")
mkpath(OUT)

specs = [
    ("smooth", 0.05, pi / 4),
    ("moderate", 0.15, pi / 6),
    ("rough", 0.30, pi / 9),
]

for (name, sigma, correlation_angle) in specs
    shape = GaussianRandomSphere(1.0; sigma=sigma, correlation_angle=correlation_angle,
        lmax=12, seed=2024, normalize_volume=true)
    plot_particle3d(joinpath(OUT, "grs_$name.svg"), shape; resolution=:medium,
        title="Gaussian random sphere: $name")
    export_obj(joinpath(OUT, "grs_$name.obj"), shape; resolution=:medium)
    println(name, ": volume=", volume(shape), " surface_area=", surface_area(shape))
end

println("Wrote Gaussian random sphere gallery to $OUT")
