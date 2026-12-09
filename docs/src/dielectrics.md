# Dielectrics

All dielectric models implement:

```julia
epsilon(model, frequency, temperature)
```

where `frequency` is in Hz and `temperature` is in K.

## Built-in Dielectric Models

- [`ConstantPermittivity`](@ref): frequency-independent complex relative permittivity.
- [`AirPermittivity`](@ref) / [`air_permittivity`](@ref): dry air (`1.0006 + 0im`).
- [`SingleDebyeModel`](@ref) & [`DoubleDebyeModel`](@ref): general single- and double-relaxation Debye models.
- [`WaterPermittivity`](@ref) / [`water_permittivity`](@ref): pure liquid water double-Debye model of Liebe, Hufford & Manabe (1991, *Int. J. Infrared Millimeter Waves* **12**, 659–675; ITU-R P.840-7), valid for `0 <= f <= 1 THz`, `233 K <= T <= 333.15 K`.
- [`IcePermittivity`](@ref) / [`ice_permittivity`](@ref): pure microwave ice Ih model of Mätzler (2006, *Thermal Microwave Radiation: Applications for Remote Sensing*, Ch. 5; ITU-R P.527-6), valid for `10 MHz <= f <= 300 GHz`, `20 K <= T <= 273.16 K`.
- [`SnowPermittivity`](@ref): dry and wet snow effective permittivity parameterized by bulk density (kg/m³) and liquid water fraction, combining air, ice, and water via any [`AbstractMixingModel`](@ref).

## Time-Harmonic Sign Convention

By default, frequency-dependent models use the engineering ``e^{+i\omega t}``
convention (``\varepsilon = \varepsilon' - i\varepsilon''``, ``\operatorname{Im}\varepsilon \le 0``).
Pass `convention=:exp_minus_iwt` to obtain the physics ``e^{-i\omega t}`` sign
(``\varepsilon' + i\varepsilon''``). When converting to `TransitionMatrices.jl`
via [`to_transition_matrices_shape`](@ref), passive refractive indices are
automatically normalized to ``\operatorname{Im}(m) \ge 0``.

## Conversion Utilities

- [`refractive_index_to_epsilon`](@ref): ``\varepsilon_r = m^2``.
- [`epsilon_to_refractive_index`](@ref): square-root branch with non-negative real part.
- [`loss_tangent`](@ref): ``|\operatorname{Im}\varepsilon| / \operatorname{Re}\varepsilon``.
- [`complex_permittivity`](@ref): construct `ComplexF64(real_eps, imag_eps)`.
