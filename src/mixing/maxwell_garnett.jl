"""
    MaxwellGarnettMixing(; host=1)

Maxwell Garnett asymmetric effective-medium mixing rule with background host
component at index `host`.
"""
Base.@kwdef struct MaxwellGarnettMixing <: AbstractMixingModel
    host::Int = 1
end

function _effective_permittivity(model::MaxwellGarnettMixing, eps_values, fractions)
    1 <= model.host <= length(eps_values) ||
        throw(ArgumentError("host index is out of bounds"))
    eps_host = eps_values[model.host]
    contrast = zero(ComplexF64)
    for i in eachindex(eps_values)
        i == model.host && continue
        contrast += fractions[i] * (eps_values[i] - eps_host) /
            (eps_values[i] + 2 * eps_host)
    end
    return ComplexF64(eps_host * (1 + 2 * contrast) / (1 - contrast))
end
