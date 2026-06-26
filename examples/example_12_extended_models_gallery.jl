using ParticleModels

const OUT = joinpath(@__DIR__, "output", "extended_models_gallery")
mkpath(OUT)

ice = ConstantPermittivity(3.17 - 0.003im)
water = ConstantPermittivity(80.0 - 8.0im)
air = ConstantPermittivity(1.0006 + 0im)

function svg_escape(text)
    s = string(text)
    s = replace(s, "&" => "&amp;")
    s = replace(s, "<" => "&lt;")
    s = replace(s, ">" => "&gt;")
    return s
end

function write_mixing_sweep(path, model, title)
    fractions = range(0.0, 0.65; length=80)
    values = ComplexF64[]
    for fw in fractions
        fair = 0.18
        fice = max(0.0, 1 - fw - fair)
        push!(values, effective_permittivity(model, [ice, water, air],
            [fice, fw, fair]; frequency=10e9, temperature=263.15))
    end
    width, height = 640, 360
    left, right, top, bottom = 58.0, 22.0, 36.0, 44.0
    plotw, ploth = width - left - right, height - top - bottom
    xs = collect(fractions)
    ys = real.(values)
    ymin, ymax = minimum(ys), maximum(ys)
    ymin == ymax && (ymin -= 1; ymax += 1)
    xmap(x) = left + (x - first(xs)) / (last(xs) - first(xs)) * plotw
    ymap(y) = top + (ymax - y) / (ymax - ymin) * ploth
    points = join(["$(xmap(xs[i])),$(ymap(ys[i]))" for i in eachindex(xs)], " ")
    open(path, "w") do io
        println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
        println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\">")
        println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
        println(io, "<text x=\"12\" y=\"23\" font-family=\"Arial, sans-serif\" font-size=\"14\" font-weight=\"bold\">$(svg_escape(title))</text>")
        println(io, "<line x1=\"$left\" y1=\"$(top + ploth)\" x2=\"$(left + plotw)\" y2=\"$(top + ploth)\" stroke=\"#333\"/>")
        println(io, "<line x1=\"$left\" y1=\"$top\" x2=\"$left\" y2=\"$(top + ploth)\" stroke=\"#333\"/>")
        println(io, "<polyline points=\"$points\" fill=\"none\" stroke=\"#2a9d8f\" stroke-width=\"2.4\"/>")
        println(io, "<text x=\"$(left + plotw / 2 - 70)\" y=\"$(height - 12)\" font-family=\"Arial, sans-serif\" font-size=\"12\">liquid-water volume fraction</text>")
        println(io, "<text x=\"12\" y=\"$(top + 18)\" font-family=\"Arial, sans-serif\" font-size=\"12\">real(eps)</text>")
        println(io, "</svg>")
    end
    return path
end

advanced_models = [
    "polder_van_santen" => PolderVanSantenMixing(),
    "self_consistent" => SelfConsistentMixing(),
    "sihvola" => SihvolaMixing(; host=1),
    "hanai" => HanaiMixing(; host=1),
    "rayleigh" => RayleighMixing(; host=1),
]

println("Advanced effective-medium sweeps at 10 GHz, 263.15 K")
for (name, model) in advanced_models
    write_mixing_sweep(joinpath(OUT, "mixing_$name.svg"), model,
        "Mixing sweep: $name")
    eps_eff = effective_permittivity(model, [ice, water, air], [0.55, 0.25, 0.20];
        frequency=10e9, temperature=263.15)
    println(rpad(name, 20), eps_eff)
end

cases = [
    (
        "01_square_pyramid",
        SquarePyramid(0.9, 1.1),
        HomogeneousMedium(EffectiveMedium(RayleighMixing(; host=3),
            [ice, water, air], [0.74, 0.06, 0.20])),
        "Square pyramid + Rayleigh mixture",
    ),
    (
        "02_pyramid_stack",
        PyramidStackParticle(; pyramid_count=16, base_width=0.32, height=0.55,
            cluster_radius=0.72, seed=204),
        HomogeneousMedium(EffectiveMedium(PolderVanSantenMixing(),
            [ice, water, air], [0.65, 0.15, 0.20])),
        "Pyramid stack + Polder-van Santen",
    ),
    (
        "03_bullet_rosette",
        BulletRosette(; arm_count=8, length=1.1, radius=0.12, seed=205),
        HomogeneousMedium(EffectiveMedium(SihvolaMixing(; host=1),
            [ice, water, air], [0.72, 0.08, 0.20])),
        "Bullet rosette + Sihvola",
    ),
    (
        "04_sector_snowflake",
        SectorSnowflake(1.0; inner_radius=0.18, thickness=0.055,
            sector_angle=pi / 4.7),
        TwoLayerMeltingSnowMedium(; core_radius_fraction=0.58, outer_radius=1.0),
        "Sector snowflake + two-layer melting medium",
    ),
    (
        "05_dendrite_snowflake",
        DendriteSnowflake(1.0; thickness=0.045, branch_strength=0.78),
        MultiPhaseMeltingSnowMedium(; mixing_model=SelfConsistentMixing()),
        "Dendrite snowflake + multiphase melting medium",
    ),
    (
        "06_voronoi_irregular_aggregate",
        VoronoiIrregularAggregate(; cell_count=10, boundary_seed_count=36,
            seed=206),
        HomogeneousMedium(EffectiveMedium(HanaiMixing(; host=1),
            [ice, water, air], [0.58, 0.24, 0.18])),
        "Voronoi irregular aggregate + Hanai",
    ),
]

for (name, shape, medium, title) in cases
    particle = Particle(shape, medium; metadata=Dict(:name => title))
    plot_particle3d(joinpath(OUT, "$(name)_surface.svg"), particle;
        resolution=:medium, title=title)
    tm_input = to_transition_matrices(particle; frequency=10e9, temperature=263.15)
    println(title, " -> kind: ", tm_input.shape.kind,
        ", model: ", tm_input.shape.model, ", epsilon: ", tm_input.epsilon)
end

println("Wrote gallery to $OUT")
