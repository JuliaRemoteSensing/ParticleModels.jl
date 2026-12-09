"""
    WienerBoundsMixing()

Mixing model returning `(lower, upper)` harmonic and arithmetic Wiener bounds
on the effective permittivity.
"""
struct WienerBoundsMixing <: AbstractMixingModel end

_effective_permittivity(::WienerBoundsMixing, eps_values, fractions) =
    _wiener_bounds_from_eps(eps_values, fractions)
