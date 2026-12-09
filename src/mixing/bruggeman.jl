"""
    BruggemanMixing(; tolerance=1e-12, max_iterations=100)

Symmetric Bruggeman self-consistent effective-medium mixing rule solved by
Newton iteration.
"""
Base.@kwdef struct BruggemanMixing <: AbstractMixingModel
    tolerance::Float64 = 1e-12
    max_iterations::Int = 100
end

function _effective_permittivity(model::BruggemanMixing, eps_values, fractions)
    eff = sum(fractions[i] * eps_values[i]^(1 / 3) for i in eachindex(eps_values))^3
    for _ in 1:model.max_iterations
        residual = zero(eff)
        derivative = zero(eff)
        for i in eachindex(eps_values)
            denominator = eps_values[i] + 2 * eff
            residual += fractions[i] * (eps_values[i] - eff) / denominator
            derivative += fractions[i] * (-3 * eps_values[i]) / denominator^2
        end
        step = residual / derivative
        eff -= step
        abs(step) <= model.tolerance * max(abs(eff), 1) && return ComplexF64(eff)
    end
    return ComplexF64(eff)
end
