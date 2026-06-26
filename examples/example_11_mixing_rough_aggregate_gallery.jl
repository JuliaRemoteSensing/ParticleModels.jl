using ParticleModels

const OUT = joinpath(@__DIR__, "output", "mixing_rough_aggregate_gallery")
mkpath(OUT)

ice = ConstantPermittivity(3.17 - 0.003im)
water = ConstantPermittivity(80.0 - 8.0im)
air = ConstantPermittivity(1.0006 + 0im)
wet_snow = ConstantPermittivity(12.0 - 1.2im)

mixing_models = [
    "maxwell_garnett" => MaxwellGarnettMixing(; host=1),
    "bruggeman" => BruggemanMixing(),
    "looyenga" => LooyengaMixing(),
    "bma" => BMAMixing(; background=1),
    "ema" => EMAMixing(; method=:bruggeman),
]

materials = [ice, water, air]
fractions = [0.62, 0.18, 0.20]

println("Effective permittivity models at 10 GHz, 263.15 K")
for (name, model) in mixing_models
    eps_eff = effective_permittivity(model, materials, fractions;
        frequency=10e9, temperature=263.15)
    println(rpad(name, 16), eps_eff)
    plot_dielectric(joinpath(OUT, "mixing_$name.svg"),
        EffectiveMedium(model, materials, fractions);
        title="Effective medium: $name")
end

cases = [
    (
        "01_random_harmonic_mg",
        RandomHarmonicParticle(1.0; sigma=0.16, lmax=7, seed=101),
        HomogeneousMedium(EffectiveMedium(MaxwellGarnettMixing(; host=1),
            [ice, water, air], [0.70, 0.10, 0.20])),
        "Random harmonic particle + Maxwell-Garnett",
    ),
    (
        "02_rough_spheroid_bruggeman",
        RoughSpheroid(1.0, 0.58; sigma=0.13, correlation_angle=pi / 10,
            lmax=10, seed=102),
        HomogeneousMedium(EffectiveMedium(BruggemanMixing(),
            [ice, water, air], [0.62, 0.18, 0.20])),
        "Rough spheroid + Bruggeman",
    ),
    (
        "03_rough_hex_looyenga",
        RoughHexagonalPrism(0.95, 1.20; sigma=0.10, correlation_angle=pi / 9,
            lmax=10, seed=103),
        HomogeneousMedium(EffectiveMedium(LooyengaMixing(),
            [ice, wet_snow, air], [0.70, 0.15, 0.15])),
        "Rough hexagonal prism + Looyenga",
    ),
    (
        "04_snow_aggregate_bma",
        SnowAggregate(; monomer_count=12, monomer_radius=0.17,
            cluster_radius=0.95, seed=104),
        HomogeneousMedium(EffectiveMedium(BMAMixing(; background=1),
            [ice, water, air], [0.72, 0.08, 0.20])),
        "Snow aggregate + BMA",
    ),
    (
        "05_melting_snowflake_ema",
        MeltingSnowflake(SnowAggregate(; monomer_count=14, monomer_radius=0.16,
            cluster_radius=1.0, seed=105); melt_fraction=0.32),
        MeltingParticleMedium(; ice_fraction=0.55, water_fraction=0.25,
            air_fraction=0.20, mixing_model=EMAMixing(; method=:bruggeman),
            water_shell=true, shell_radius=0.85),
        "Melting snowflake + EMA medium",
    ),
]

for (name, shape, medium, title) in cases
    particle = Particle(shape, medium; metadata=Dict(:name => title))
    plot_particle3d(joinpath(OUT, "$(name)_surface.svg"), particle;
        resolution=:medium, title=title)
    tm_input = to_transition_matrices(particle; frequency=10e9, temperature=263.15)
    println(title, " -> TransitionMatrices kind: ", tm_input.shape.kind,
        ", epsilon: ", tm_input.epsilon)
end

println("Wrote gallery to $OUT")
