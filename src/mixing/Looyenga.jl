struct LooyengaMixing <: AbstractMixingModel end

_effective_permittivity(::LooyengaMixing, eps_values, fractions) =
    ComplexF64(sum(fractions[i] * eps_values[i]^(1 / 3) for i in eachindex(eps_values))^3)
