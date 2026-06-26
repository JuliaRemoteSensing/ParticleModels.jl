struct WienerBoundsMixing <: AbstractMixingModel end

_effective_permittivity(::WienerBoundsMixing, eps_values, fractions) =
    _wiener_bounds_from_eps(eps_values, fractions)
