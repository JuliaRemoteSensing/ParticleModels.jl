# Dielectrics

All dielectric models implement:

```julia
epsilon(model, frequency, temperature)
```

where `frequency` is in Hz and `temperature` is in K.

## Analytical Dispersion & Tabulated Spectra

- [`ConstantPermittivity`](@ref): frequency-independent complex relative permittivity.
- [`AirPermittivity`](@ref) / [`air_permittivity`](@ref): dry air (`1.0006 + 0im`).
- [`SingleDebyeModel`](@ref) & [`DoubleDebyeModel`](@ref): single- and double-relaxation Debye models.
- [`ColeColeModel`](@ref) & [`HavriliakNegamiModel`](@ref): broadened and asymmetric relaxation models.
- [`DrudeModel`](@ref), [`LorentzModel`](@ref), & [`DrudeLorentzModel`](@ref): free-electron metals, plasmonic particles, black carbon, and optical/IR mineral dust vibrational resonances.
- [`TabulatedPermittivity`](@ref): linear or log-frequency interpolation of tabulated complex permittivities or refractive-index spectra, paired with [`parse_refractive_index_table`](@ref) and [`load_refractive_index_table`](@ref) for Warren & Brandt (2008) ice, `refractiveindex.info` CSV, OPAC aerosols, and HITRAN databases.

## Atmospheric & Ocean Water

- [`WaterPermittivity`](@ref) / [`water_permittivity`](@ref): Liebe, Hufford & Manabe (1991, *Int. J. Infrared Millimeter Waves* **12**, 659–675; ITU-R P.840-7) double-Debye pure liquid water (`0–1 THz`, `233–333.15 K`).
- [`MeissnerWentzWaterPermittivity`](@ref): Meissner & Wentz (2004, *IEEE TGRS* **42**, 1836–1849; 2012, *IEEE TGRS* **50**, 3004–3026) pure and saline seawater (`0–40 PSU`, `0–500 GHz`).
- [`TurnerKneifelCadedduWaterPermittivity`](@ref): Turner, Kneifel & Cadeddu (2016, *J. Atmos. Oceanic Technol.* **33**, 33–44) supercooled cloud liquid water down to `-40 °C` (`0–500 GHz`).

## Ice & Snow

- [`IcePermittivity`](@ref) / [`ice_permittivity`](@ref): Mätzler (2006, *Thermal Microwave Radiation: Applications for Remote Sensing*, Ch. 5; ITU-R P.527-6) microwave ice Ih (`10 MHz–300 GHz`, `20–273.16 K`).
- [`HuffordIcePermittivity`](@ref): Hufford (1991, *Int. J. Infrared Millimeter Waves* **12**, 677–682; Mätzler 1998) pure ice up to `1 THz` (`200–273.16 K`).
- [`SnowPermittivity`](@ref): dry and wet snow effective permittivity parameterized by bulk density (kg/m³) and liquid water fraction.

## Land: Soil & Vegetation

- [`DobsonSoilPermittivity`](@ref): Dobson et al. (1985, *IEEE TGRS* **GE-23**, 35–46) and Peplinski et al. (1995, *IEEE TGRS* **33**, 803–807) semi-empirical moist soil model (`0.3–18 GHz`).
- [`UlabyElRayesVegetationPermittivity`](@ref): Ulaby & El-Rayes (1987, *IEEE TGRS* **GE-25**, 550–557) Debye–Cole dual-dispersion vegetation model (`0.2–20 GHz`).

## Time-Harmonic Sign Convention

By default, all frequency-dependent models use the physics ``e^{-i\omega t}``
convention (``\varepsilon = \varepsilon' + i\varepsilon''``,
``\operatorname{Im}\varepsilon \ge 0``, ``\operatorname{Im}(m) \ge 0``),
matching `TransitionMatrices.jl`, ADDA, DDSCAT, IGOM, SMRT, and PAMTRA.
Pass `convention=:exp_plus_iwt` to obtain the engineering ``e^{+i\omega t}``
sign (``\varepsilon' - i\varepsilon''``). All solver adapters
([`to_transition_matrices_shape`](@ref), [`to_dda_dipoles`](@ref),
[`to_igom_mesh`](@ref)) also normalize passive refractive indices to
``\operatorname{Im}(m) \ge 0`` by default (`passive=true`) for safety even when
user-supplied `ConstantPermittivity` values carry negative imaginary parts.

## Conversion Utilities

- [`refractive_index_to_epsilon`](@ref): ``\varepsilon_r = m^2``.
- [`epsilon_to_refractive_index`](@ref): square-root branch with non-negative real part.
- [`loss_tangent`](@ref): ``|\operatorname{Im}\varepsilon| / \operatorname{Re}\varepsilon``.
- [`complex_permittivity`](@ref): construct `ComplexF64(real_eps, imag_eps)`.
