function _validate_depolarization_factors(depolarization)
    factors = Tuple(Float64.(depolarization))
    length(factors) == 3 ||
        throw(ArgumentError("depolarization must contain three principal-axis factors"))
    all(x -> 0 <= x <= 1, factors) ||
        throw(ArgumentError("depolarization factors must be between 0 and 1"))
    isapprox(sum(factors), 1.0; atol=1e-10, rtol=1e-10) ||
        throw(ArgumentError("depolarization factors must sum to one"))
    return factors
end

function _newton_complex(initial, residual_derivative; tolerance=1e-12, max_iterations=100)
    eff = ComplexF64(initial)
    for _ in 1:max_iterations
        residual, derivative = residual_derivative(eff)
        abs(derivative) > eps(Float64) ||
            throw(ArgumentError("effective-medium derivative vanished during Newton iteration"))
        step = residual / derivative
        eff -= step
        abs(step) <= tolerance * max(abs(eff), 1) && return ComplexF64(eff)
    end
    return ComplexF64(eff)
end

"""
    PolderVanSantenMixing(; depolarization=(1/3, 1/3, 1/3))

Self-consistent Polder-van Santen effective medium for randomly oriented
ellipsoidal phases.

Reference:
Polder, D. and van Santen, J. H. (1946), "The effective permeability of
mixtures of solids", Physica.

Formula:

```math
\\sum_i f_i \\frac{1}{3}\\sum_{k=1}^{3}
\\frac{\\epsilon_i-\\epsilon_e}
     {\\epsilon_e + L_k(\\epsilon_i-\\epsilon_e)} = 0,
\\qquad \\sum_{k=1}^{3} L_k = 1.
```

For `L_k = 1/3` the equation is algebraically equivalent to the symmetric
Bruggeman formula for spherical inclusions.
"""
struct PolderVanSantenMixing <: AbstractMixingModel
    depolarization::NTuple{3,Float64}
    tolerance::Float64
    max_iterations::Int
end

function PolderVanSantenMixing(; depolarization=(1 / 3, 1 / 3, 1 / 3),
        tolerance::Real=1e-12, max_iterations::Integer=100)
    factors = _validate_depolarization_factors(depolarization)
    tolerance > 0 || throw(ArgumentError("tolerance must be positive"))
    max_iterations >= 1 || throw(ArgumentError("max_iterations must be positive"))
    return PolderVanSantenMixing(factors, Float64(tolerance), Int(max_iterations))
end

function _effective_permittivity(model::PolderVanSantenMixing, eps_values, fractions)
    initial = _effective_permittivity(LooyengaMixing(), eps_values, fractions)
    residual_derivative = function (eff)
        residual = zero(ComplexF64)
        derivative = zero(ComplexF64)
        for i in eachindex(eps_values)
            eps_i = eps_values[i]
            for L in model.depolarization
                denom = eff + L * (eps_i - eff)
                residual += fractions[i] * (eps_i - eff) / denom / 3
                derivative += fractions[i] * (-eps_i) / denom^2 / 3
            end
        end
        return residual, derivative
    end
    return _newton_complex(initial, residual_derivative;
        tolerance=model.tolerance, max_iterations=model.max_iterations)
end

"""
    SelfConsistentMixing(; depolarization=(1/3, 1/3, 1/3))

General self-consistent ellipsoidal-inclusion model. This is the same
fixed-point equation as `PolderVanSantenMixing`, exposed under the common
"self-consistent effective medium" name used in scattering and composite-media
literature.

Formula:

```math
\\sum_i f_i \\left<\\frac{\\epsilon_i-\\epsilon_e}
{\\epsilon_e + L(\\epsilon_i-\\epsilon_e)}\\right>_L = 0.
```
"""
struct SelfConsistentMixing <: AbstractMixingModel
    depolarization::NTuple{3,Float64}
    tolerance::Float64
    max_iterations::Int
end

function SelfConsistentMixing(; depolarization=(1 / 3, 1 / 3, 1 / 3),
        tolerance::Real=1e-12, max_iterations::Integer=100)
    factors = _validate_depolarization_factors(depolarization)
    tolerance > 0 || throw(ArgumentError("tolerance must be positive"))
    max_iterations >= 1 || throw(ArgumentError("max_iterations must be positive"))
    return SelfConsistentMixing(factors, Float64(tolerance), Int(max_iterations))
end

function _effective_permittivity(model::SelfConsistentMixing, eps_values, fractions)
    return _effective_permittivity(PolderVanSantenMixing(;
        depolarization=model.depolarization,
        tolerance=model.tolerance,
        max_iterations=model.max_iterations,
    ), eps_values, fractions)
end

"""
    SihvolaMixing(; host=1, depolarization=(1/3, 1/3, 1/3))

Sihvola-Kong host-inclusion effective medium for ellipsoidal inclusions.

Reference:
Sihvola, A. H. and Kong, J. A. (1988), "Effective permittivity of dielectric
mixtures", IEEE Transactions on Geoscience and Remote Sensing.

For a host `h`, inclusion `i`, inclusion fraction `f_i`, and principal-axis
depolarization factors `L_k`, this implementation uses the random-orientation
average

```math
\\epsilon_e = \\epsilon_h +
\\sum_{i\\ne h}\\frac{f_i}{3}\\sum_{k=1}^{3}
\\frac{\\epsilon_h(\\epsilon_i-\\epsilon_h)}
     {\\epsilon_h + (1-f_\\mathrm{inc})L_k(\\epsilon_i-\\epsilon_h)} ,
```

where `f_inc` is the total non-host volume fraction. For spheres this reduces
to the Maxwell-Garnett/Sihvola-Kong form.
"""
struct SihvolaMixing <: AbstractMixingModel
    host::Int
    depolarization::NTuple{3,Float64}
end

function SihvolaMixing(; host::Integer=1,
        depolarization=(1 / 3, 1 / 3, 1 / 3))
    host >= 1 || throw(ArgumentError("host index must be positive"))
    return SihvolaMixing(Int(host), _validate_depolarization_factors(depolarization))
end

function _effective_permittivity(model::SihvolaMixing, eps_values, fractions)
    1 <= model.host <= length(eps_values) ||
        throw(ArgumentError("host index is out of bounds"))
    eps_host = eps_values[model.host]
    f_inc = sum(fractions[i] for i in eachindex(fractions) if i != model.host)
    eff = eps_host
    for i in eachindex(eps_values)
        i == model.host && continue
        delta = eps_values[i] - eps_host
        for L in model.depolarization
            eff += fractions[i] * eps_host * delta /
                (eps_host + (1 - f_inc) * L * delta) / 3
        end
    end
    return ComplexF64(eff)
end

"""
    HanaiMixing(; host=1, inclusion=nothing)

Asymmetric Hanai-Bruggeman formula for a dispersed inclusion phase embedded in
a continuous host.

Reference:
Hanai, T. (1960), "Theory of the dielectric dispersion due to the interfacial
polarization and its application to emulsions", Kolloid-Zeitschrift.

For one inclusion phase with volume fraction `f`,

```math
\\left(\\frac{\\epsilon_i-\\epsilon_e}{\\epsilon_i-\\epsilon_h}\\right)
\\left(\\frac{\\epsilon_h}{\\epsilon_e}\\right)^{1/3} = 1-f .
```

For more than two phases, inclusions are added sequentially in the order given.
"""
Base.@kwdef struct HanaiMixing <: AbstractMixingModel
    host::Int = 1
    inclusion::Union{Nothing,Int} = nothing
    tolerance::Float64 = 1e-12
    max_iterations::Int = 100
end

function _hanai_binary(eps_host, eps_inclusion, fraction; tolerance=1e-12,
        max_iterations=100)
    f = Float64(fraction)
    f <= 0 && return ComplexF64(eps_host)
    f >= 1 && return ComplexF64(eps_inclusion)
    abs(eps_inclusion - eps_host) > eps(Float64) || return ComplexF64(eps_host)
    initial = _effective_permittivity(MaxwellGarnettMixing(; host=1),
        ComplexF64[eps_host, eps_inclusion], Float64[1 - f, f])
    residual_derivative = function (eff)
        a = (eps_inclusion - eff) / (eps_inclusion - eps_host)
        b = (eps_host / eff)^(1 / 3)
        residual = a * b - (1 - f)
        derivative = -b / (eps_inclusion - eps_host) - a * b / (3 * eff)
        return residual, derivative
    end
    return _newton_complex(initial, residual_derivative;
        tolerance=tolerance, max_iterations=max_iterations)
end

function _effective_permittivity(model::HanaiMixing, eps_values, fractions)
    1 <= model.host <= length(eps_values) ||
        throw(ArgumentError("host index is out of bounds"))
    if !isnothing(model.inclusion)
        1 <= model.inclusion <= length(eps_values) ||
            throw(ArgumentError("inclusion index is out of bounds"))
        model.inclusion == model.host &&
            throw(ArgumentError("inclusion index must differ from host index"))
    end
    eff = eps_values[model.host]
    remaining_host_fraction = fractions[model.host]
    indices = isnothing(model.inclusion) ?
        [i for i in eachindex(eps_values) if i != model.host] :
        [model.inclusion]
    for i in indices
        local_total = remaining_host_fraction + fractions[i]
        local_total <= 0 && continue
        local_fraction = fractions[i] / local_total
        eff = _hanai_binary(eff, eps_values[i], local_fraction;
            tolerance=model.tolerance, max_iterations=model.max_iterations)
        remaining_host_fraction = local_total
    end
    return ComplexF64(eff)
end

"""
    RayleighMixing(; host=1, depolarization=(1/3, 1/3, 1/3))

Dilute Rayleigh mixing approximation for small inclusions in a host.

Reference:
Rayleigh, Lord (1892), "On the influence of obstacles arranged in rectangular
order upon the properties of a medium", Philosophical Magazine.

This implementation uses the first-order polarizability sum

```math
\\epsilon_e = \\epsilon_h\\left[
1 + \\sum_{i\\ne h} f_i \\sum_{k=1}^{3}
\\frac{\\epsilon_i-\\epsilon_h}
     {\\epsilon_h + L_k(\\epsilon_i-\\epsilon_h)}
\\right].
```

It is intended for low inclusion fractions; use Maxwell-Garnett, Sihvola, or
self-consistent models outside the dilute limit.
"""
struct RayleighMixing <: AbstractMixingModel
    host::Int
    depolarization::NTuple{3,Float64}
end

function RayleighMixing(; host::Integer=1,
        depolarization=(1 / 3, 1 / 3, 1 / 3))
    host >= 1 || throw(ArgumentError("host index must be positive"))
    return RayleighMixing(Int(host), _validate_depolarization_factors(depolarization))
end

function _effective_permittivity(model::RayleighMixing, eps_values, fractions)
    1 <= model.host <= length(eps_values) ||
        throw(ArgumentError("host index is out of bounds"))
    eps_host = eps_values[model.host]
    polarizability = zero(ComplexF64)
    for i in eachindex(eps_values)
        i == model.host && continue
        delta = eps_values[i] - eps_host
        for L in model.depolarization
            polarizability += fractions[i] * delta / (eps_host + L * delta)
        end
    end
    return ComplexF64(eps_host * (1 + polarizability))
end
