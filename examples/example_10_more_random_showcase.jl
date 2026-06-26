using ParticleModels

const OUT = joinpath(@__DIR__, "output", "more_random_showcase")
mkpath(OUT)

shape = GaussianRandomSphere(1.0; sigma=0.42, correlation_angle=pi / 24,
    lmax=28, seed=88231, normalize_volume=true)

println("GaussianRandomSphere more-random showcase")
println("volume = ", volume(shape))
println("surface_area = ", surface_area(shape))

plot_particle3d(joinpath(OUT, "more_random_grs_smooth.svg"), shape;
    resolution=(96, 192),
    title="More random Gaussian random sphere",
    base_color=(82, 154, 179),
    stroke_color="#24576b",
    stroke_width=0.0,
    width=920,
    height=760,
    camera=(2.4, -3.8, 2.1),
    light=(2.0, -2.6, 4.0))

export_obj(joinpath(OUT, "more_random_grs.obj"), shape; resolution=(96, 192))

println("Wrote smoother random-particle files to $OUT")
