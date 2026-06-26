_as_medium_model(model::AbstractMediumModel) = model
_as_medium_model(model::AbstractDielectricModel) = HomogeneousMedium(model)
_as_medium_model(eps::Number) = HomogeneousMedium(eps)

"""
    TwoLayerMeltingSnowMedium(; core_radius_fraction=0.7, outer_radius=1)

Empirical two-layer melting-snow medium with an inner ice-rich core and a
water-rich shell.

The default core and shell dielectric constants are computed from ice, water,
and air using user-selectable effective-medium models:

```math
\\epsilon(\\mathbf r) =
\\begin{cases}
\\epsilon_\\mathrm{core}, & |\\mathbf r| \\le a R, \\\\
\\epsilon_\\mathrm{shell}, & a R < |\\mathbf r| \\le R,
\\end{cases}
```

where `a = core_radius_fraction` and `R = outer_radius`.
"""
struct TwoLayerMeltingSnowMedium{C<:AbstractMediumModel,S<:AbstractMediumModel} <:
        AbstractMediumModel
    core::C
    shell::S
    core_radius_fraction::Float64
    outer_radius::Float64
end

function TwoLayerMeltingSnowMedium(; core=nothing, shell=nothing,
        ice=3.17 - 0.003im, water=80.0 - 8.0im, air=1.0006 + 0im,
        core_fractions=(0.78, 0.04, 0.18), shell_fractions=(0.28, 0.58, 0.14),
        core_mixing_model::AbstractMixingModel=LooyengaMixing(),
        shell_mixing_model::AbstractMixingModel=MaxwellGarnettMixing(; host=2),
        core_radius_fraction::Real=0.7, outer_radius::Real=1.0)
    core_fraction = Float64(core_radius_fraction)
    0 < core_fraction < 1 ||
        throw(ArgumentError("core_radius_fraction must be between zero and one"))
    outer = _require_positive("outer_radius", outer_radius)
    materials = (_as_dielectric(ice), _as_dielectric(water), _as_dielectric(air))
    core_medium = isnothing(core) ?
        HomogeneousMedium(EffectiveMedium(core_mixing_model, materials, core_fractions)) :
        _as_medium_model(core)
    shell_medium = isnothing(shell) ?
        HomogeneousMedium(EffectiveMedium(shell_mixing_model, materials, shell_fractions)) :
        _as_medium_model(shell)
    return TwoLayerMeltingSnowMedium{typeof(core_medium),typeof(shell_medium)}(
        core_medium, shell_medium, core_fraction, outer)
end

function epsilon_at(medium::TwoLayerMeltingSnowMedium, x::Real, y::Real, z::Real,
        frequency::Real, temperature::Real)
    r = _radius3(x, y, z)
    selected = r <= medium.core_radius_fraction * medium.outer_radius ?
        medium.core : medium.shell
    return epsilon_at(selected, x, y, z, frequency, temperature)
end

"""
    MultiPhaseMeltingSnowMedium(; center_fractions, surface_fractions)

Empirical three-phase melting-snow medium with radial enrichment of liquid
water toward the surface.

At normalized radius `s = clamp((|r|/R)^p, 0, 1)`, fractions are interpolated
between center and surface values:

```math
f_j(r) = (1-s) f_{j,0} + s f_{j,1}, \\qquad
s = \\min\\left[1, \\left(|\\mathbf r|/R\\right)^p\\right],
```

and the local permittivity is obtained from the selected effective-medium
formula for the ice-water-air mixture.
"""
struct MultiPhaseMeltingSnowMedium{M<:AbstractMixingModel,I<:AbstractDielectricModel,
        W<:AbstractDielectricModel,A<:AbstractDielectricModel} <: AbstractMediumModel
    mixing_model::M
    ice::I
    water::W
    air::A
    center_fractions::NTuple{3,Float64}
    surface_fractions::NTuple{3,Float64}
    outer_radius::Float64
    exponent::Float64
end

function MultiPhaseMeltingSnowMedium(; ice=3.17 - 0.003im, water=80.0 - 8.0im,
        air=1.0006 + 0im, center_fractions=(0.72, 0.08, 0.20),
        surface_fractions=(0.22, 0.62, 0.16),
        mixing_model::AbstractMixingModel=PolderVanSantenMixing(),
        outer_radius::Real=1.0, exponent::Real=1.6)
    center = _normalize_fractions(center_fractions)
    surface = _normalize_fractions(surface_fractions)
    outer = _require_positive("outer_radius", outer_radius)
    p = _require_positive("exponent", exponent)
    ice_model = _as_dielectric(ice)
    water_model = _as_dielectric(water)
    air_model = _as_dielectric(air)
    return MultiPhaseMeltingSnowMedium{typeof(mixing_model),typeof(ice_model),
        typeof(water_model),typeof(air_model)}(
        mixing_model,
        ice_model,
        water_model,
        air_model,
        (center[1], center[2], center[3]),
        (surface[1], surface[2], surface[3]),
        outer,
        p,
    )
end

function _interpolated_fractions(medium::MultiPhaseMeltingSnowMedium, r)
    s = clamp((Float64(r) / medium.outer_radius)^medium.exponent, 0.0, 1.0)
    fractions = ntuple(i -> (1 - s) * medium.center_fractions[i] +
        s * medium.surface_fractions[i], 3)
    normalized = _normalize_fractions(fractions)
    return (normalized[1], normalized[2], normalized[3])
end

function epsilon_at(medium::MultiPhaseMeltingSnowMedium, x::Real, y::Real, z::Real,
        frequency::Real, temperature::Real)
    fractions = _interpolated_fractions(medium, _radius3(x, y, z))
    return effective_permittivity(medium.mixing_model,
        (medium.ice, medium.water, medium.air), fractions;
        frequency=frequency, temperature=temperature)
end
