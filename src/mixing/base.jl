"""
    EffectiveMedium(model, materials, fractions)

Dielectric model that evaluates an effective permittivity from a mixing rule,
component materials, and volume fractions.
"""
struct EffectiveMedium{M<:AbstractMixingModel} <: AbstractDielectricModel
    model::M
    materials::Vector{AbstractDielectricModel}
    fractions::Vector{Float64}
end

function _normalize_fractions(fractions)
    fs = Float64.(collect(fractions))
    isempty(fs) && throw(ArgumentError("fractions cannot be empty"))
    all(>=(0), fs) || throw(ArgumentError("fractions must be non-negative"))
    total = sum(fs)
    total > 0 || throw(ArgumentError("fractions must have a positive sum"))
    return fs ./ total
end

function _material_list(materials)
    mats = [_as_dielectric(m) for m in materials]
    isempty(mats) && throw(ArgumentError("materials cannot be empty"))
    return AbstractDielectricModel[mats...]
end

function _material_eps(materials, frequency, temperature)
    return ComplexF64[epsilon(_as_dielectric(m), frequency, temperature) for m in materials]
end

function EffectiveMedium(model::M, materials, fractions) where {M<:AbstractMixingModel}
    mats = _material_list(materials)
    fs = _normalize_fractions(fractions)
    length(mats) == length(fs) ||
        throw(ArgumentError("materials and fractions must have the same length"))
    return EffectiveMedium{M}(model, mats, fs)
end

"""
    effective_permittivity(model, materials, fractions; frequency=0, temperature=293.15)

Compute the effective complex relative permittivity for a mixing model.
"""
function effective_permittivity(model::AbstractMixingModel, materials, fractions;
        frequency=0.0, temperature=293.15)
    eps_values = _material_eps(materials, frequency, temperature)
    fs = _normalize_fractions(fractions)
    length(eps_values) == length(fs) ||
        throw(ArgumentError("materials and fractions must have the same length"))
    return _effective_permittivity(model, eps_values, fs)
end

"""
    mix(model::AbstractMixingModel, materials, fractions; frequency=0.0, temperature=293.15)

Alias for [`effective_permittivity`](@ref).
"""
mix(model::AbstractMixingModel, materials, fractions; kwargs...) =
    effective_permittivity(model, materials, fractions; kwargs...)

epsilon(medium::EffectiveMedium, frequency::Real, temperature::Real) =
    effective_permittivity(medium.model, medium.materials, medium.fractions;
        frequency=frequency, temperature=temperature)

function _effective_permittivity(model::AbstractMixingModel, eps_values, fractions)
    throw(MethodError(_effective_permittivity, (model, eps_values, fractions)))
end

function _wiener_bounds_from_eps(eps_values, fractions)
    lower = inv(sum(fractions[i] / eps_values[i] for i in eachindex(eps_values)))
    upper = sum(fractions[i] * eps_values[i] for i in eachindex(eps_values))
    return (lower=ComplexF64(lower), upper=ComplexF64(upper))
end

"""
    wiener_bounds(materials, fractions; frequency=0, temperature=293.15)

Return harmonic lower and arithmetic upper Wiener bounds.
"""
function wiener_bounds(materials, fractions; frequency=0.0, temperature=293.15)
    eps_values = _material_eps(materials, frequency, temperature)
    fs = _normalize_fractions(fractions)
    return _wiener_bounds_from_eps(eps_values, fs)
end
