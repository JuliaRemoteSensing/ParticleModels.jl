"""
    MeltingParticleMedium(; ice_fraction, water_fraction, air_fraction,
        mixing_model=BruggemanMixing(), water_shell=false, shell_radius=0.85)

Ice-water-air melting-particle medium. The interior uses an effective medium
computed from the selected mixing model. If `water_shell=true`, points with
radius larger than `shell_radius` use liquid-water permittivity.
"""
struct MeltingParticleMedium{M<:AbstractMixingModel,I<:AbstractDielectricModel,
        W<:AbstractDielectricModel,A<:AbstractDielectricModel} <: AbstractMediumModel
    mixing_model::M
    ice::I
    water::W
    air::A
    fractions::NTuple{3,Float64}
    water_shell::Bool
    shell_radius::Float64
end

function MeltingParticleMedium(; ice=3.17 - 0.003im, water=80.0 - 8.0im,
        air=1.0006 + 0im, ice_fraction::Real=0.55, water_fraction::Real=0.25,
        air_fraction::Real=0.20, mixing_model::AbstractMixingModel=BruggemanMixing(),
        water_shell::Bool=false, shell_radius::Real=0.85)
    fractions = _normalize_fractions((ice_fraction, water_fraction, air_fraction))
    shell = Float64(shell_radius)
    shell > 0 || throw(ArgumentError("shell_radius must be positive"))
    ice_model = _as_dielectric(ice)
    water_model = _as_dielectric(water)
    air_model = _as_dielectric(air)
    return MeltingParticleMedium{typeof(mixing_model),typeof(ice_model),
        typeof(water_model),typeof(air_model)}(
        mixing_model,
        ice_model,
        water_model,
        air_model,
        (fractions[1], fractions[2], fractions[3]),
        water_shell,
        shell,
    )
end

function epsilon_at(medium::MeltingParticleMedium, x::Real, y::Real, z::Real,
        frequency::Real, temperature::Real)
    if medium.water_shell && _radius3(x, y, z) >= medium.shell_radius
        return epsilon(medium.water, frequency, temperature)
    end
    return effective_permittivity(medium.mixing_model,
        (medium.ice, medium.water, medium.air), medium.fractions;
        frequency=frequency, temperature=temperature)
end
