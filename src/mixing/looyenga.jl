"""
    LooyengaMixing()

Looyenga cube-root effective-medium mixing rule:
``\\varepsilon_{\\mathrm{eff}}^{1/3} = \\sum_i f_i \\varepsilon_i^{1/3}``.
"""
struct LooyengaMixing <: AbstractMixingModel end

_effective_permittivity(::LooyengaMixing, eps_values, fractions) =
    ComplexF64(sum(fractions[i] * eps_values[i]^(1 / 3) for i in eachindex(eps_values))^3)
