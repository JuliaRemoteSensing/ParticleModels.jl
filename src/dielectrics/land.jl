"""
    DobsonSoilPermittivity(volumetric_moisture; sand_fraction=0.5, clay_fraction=0.2,
                           bulk_density=1.4, particle_density=2.66,
                           water=WaterPermittivity(), convention=:exp_minus_iwt)

Semi-empirical microwave dielectric mixing model for moist soils of Dobson et al.
(1985, *IEEE Trans. Geosci. Remote Sens.* **GE-23**(1), 35–46) with the
Peplinski et al. (1995, *IEEE Trans. Geosci. Remote Sens.* **33**(3), 803–807)
effective conductivity and low-frequency (`0.3–1.4 GHz`) extension.

Parameters:
- `volumetric_moisture`: volumetric soil water content `m_v ∈ [0, 1]` (m³/m³)
- `sand_fraction`, `clay_fraction`: textural mass fractions in `[0, 1]` with `S + C <= 1`
- `bulk_density`: dry soil bulk density `ρ_b` in g/cm³ (default `1.4`)
- `particle_density`: solid soil particle density `ρ_s` in g/cm³ (default `2.66`)

Valid for `0.3 GHz <= f <= 18 GHz` and above-freezing temperatures `T >= 273.15 K`.
"""
struct DobsonSoilPermittivity{W<:AbstractDielectricModel} <: AbstractDielectricModel
    volumetric_moisture::Float64
    sand_fraction::Float64
    clay_fraction::Float64
    bulk_density::Float64
    particle_density::Float64
    water::W
    convention::Symbol
    function DobsonSoilPermittivity(volumetric_moisture::Real;
            sand_fraction::Real=0.5, clay_fraction::Real=0.2,
            bulk_density::Real=1.4, particle_density::Real=2.66,
            water::W=WaterPermittivity(), convention::Symbol=:exp_minus_iwt) where
            {W<:AbstractDielectricModel}
        mv = Float64(volumetric_moisture)
        S = Float64(sand_fraction)
        C = Float64(clay_fraction)
        rhob = Float64(bulk_density)
        rhos = Float64(particle_density)
        (isfinite(mv) && 0.0 <= mv <= 1.0) ||
            throw(ArgumentError("volumetric_moisture must lie in [0, 1]"))
        (isfinite(S) && isfinite(C) && 0.0 <= S && 0.0 <= C && S + C <= 1.0 + 1e-12) ||
            throw(ArgumentError("sand_fraction and clay_fraction must be non-negative with sum <= 1"))
        (isfinite(rhob) && isfinite(rhos) && 0.0 < rhob <= rhos) ||
            throw(ArgumentError("densities must satisfy 0 < bulk_density <= particle_density"))
        return new{W}(mv, S, C, rhob, rhos, water, _check_time_convention(convention))
    end
end

function epsilon(model::DobsonSoilPermittivity, frequency::Real, temperature::Real)
    f = Float64(frequency)
    T = Float64(temperature)
    (isfinite(f) && 3.0e8 <= f <= 1.8e10) ||
        throw(ArgumentError("DobsonSoilPermittivity frequency must be in [0.3, 18] GHz (got $frequency Hz)"))
    (isfinite(T) && 273.15 <= T <= 333.15) ||
        throw(ArgumentError("DobsonSoilPermittivity temperature must be in [273.15, 333.15] K (got $temperature K)"))

    f_ghz = f * 1.0e-9
    mv = model.volumetric_moisture
    S = model.sand_fraction
    C = model.clay_fraction
    rhob = model.bulk_density
    rhos = model.particle_density
    alpha = 0.65
    eps_s = (1.01 + 0.44 * rhos)^2 - 0.062

    if mv == 0.0
        eps_dry_raw = (1.0 + (rhob / rhos) * (eps_s^alpha - 1.0))^(1.0 / alpha)
        eps_dry = f_ghz < 1.4 ? max(1.0, 1.15 * eps_dry_raw - 0.68) : eps_dry_raw
        return _pack_permittivity(eps_dry, 0.0, model.convention)
    end

    beta_p = 1.2748 - 0.519 * S - 0.152 * C
    beta_pp = 1.33797 - 0.603 * S - 0.166 * C

    eps_w = epsilon(model.water, f, T)
    eps_fw_re = real(eps_w)
    eps_fw_loss = abs(imag(eps_w))

    # Effective conductivity (Peplinski et al. 1995 / Dobson et al. 1985)
    sigma_eff = if f_ghz < 1.4
        max(0.0, 0.0467 + 0.2204 * rhob - 0.4111 * S + 0.6614 * C)
    else
        max(0.0, -1.645 + 1.939 * rhob - 2.25622 * S + 1.594 * C)
    end
    # 1 / (2π ε₀ f) in SI with f in GHz: 1 / (2π * 8.854187817e-12 * 1e9) = 17.97510
    eps_fw_loss_eff = eps_fw_loss + (17.97510 * sigma_eff / f_ghz) * ((rhos - rhob) / (rhos * mv))

    base_re = 1.0 + (rhob / rhos) * (eps_s^alpha - 1.0) + (mv^beta_p) * (eps_fw_re^alpha) - mv
    eps_re_raw = max(1.0, base_re)^(1.0 / alpha)
    eps_re = f_ghz < 1.4 ? max(1.0, 1.15 * eps_re_raw - 0.68) : eps_re_raw
    eps_loss = ((mv^beta_pp) * (eps_fw_loss_eff^alpha))^(1.0 / alpha)
    return _pack_permittivity(eps_re, eps_loss, model.convention)
end

"""
    UlabyElRayesVegetationPermittivity(gravimetric_moisture; conductivity=1.27,
                                       convention=:exp_minus_iwt)

Debye–Cole dual-dispersion microwave dielectric model for vegetation material
(leaves, stalks, trunks) of Ulaby & El-Rayes (1987, *IEEE Trans. Geosci. Remote
Sens.* **GE-25**(5), 550–557), valid for `0.2 GHz <= f <= 20 GHz` and
gravimetric moisture content `0 <= M_g <= 0.7`.

Combines a non-dispersive dry-vegetation residual ``\\varepsilon_r``, a
saline free-water Debye component (conductivity `sigma`, default `1.27 S/m`),
and a bound-water Cole–Cole (``\\alpha = 0.5``) component.
"""
struct UlabyElRayesVegetationPermittivity <: AbstractDielectricModel
    gravimetric_moisture::Float64
    conductivity::Float64
    convention::Symbol
    function UlabyElRayesVegetationPermittivity(gravimetric_moisture::Real;
            conductivity::Real=1.27, convention::Symbol=:exp_minus_iwt)
        mg = Float64(gravimetric_moisture)
        sig = Float64(conductivity)
        (isfinite(mg) && 0.0 <= mg <= 0.7) ||
            throw(ArgumentError("gravimetric_moisture must lie in [0, 0.7] (got $gravimetric_moisture)"))
        (isfinite(sig) && sig >= 0.0) ||
            throw(ArgumentError("conductivity must be finite and non-negative"))
        return new(mg, sig, _check_time_convention(convention))
    end
end

function epsilon(model::UlabyElRayesVegetationPermittivity, frequency::Real, temperature::Real)
    f = Float64(frequency)
    (isfinite(f) && 2.0e8 <= f <= 2.0e10) ||
        throw(ArgumentError("UlabyElRayesVegetationPermittivity frequency must be in [0.2, 20] GHz (got $frequency Hz)"))
    f_ghz = f * 1.0e-9
    mg = model.gravimetric_moisture
    eps_r = 1.7 - 0.74 * mg + 6.16 * mg * mg
    v_fw = max(0.0, mg * (0.55 * mg - 0.076))
    v_b = 4.64 * mg * mg / (1.0 + 7.36 * mg * mg)
    # Free water (Debye + ionic conductivity) and bound water (Cole-Cole alpha=0.5) under e^{+iωt}
    eps_fw = 4.9 + 75.0 / ComplexF64(1.0, f_ghz / 18.0) - ComplexF64(0.0, 18.0 * model.conductivity / f_ghz)
    eps_b = 2.9 + 55.0 / (1.0 + sqrt(ComplexF64(0.0, f_ghz / 0.18)))
    eps_plus = eps_r + v_fw * eps_fw + v_b * eps_b
    return model.convention === :exp_plus_iwt ? eps_plus : conj(eps_plus)
end
