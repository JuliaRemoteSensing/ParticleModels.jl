"""
    WaterPermittivity(; convention=:exp_minus_iwt)

Frequency- and temperature-dependent complex relative permittivity of pure
liquid water using the double-Debye model of Liebe, Hufford & Manabe (1991,
*Int. J. Infrared Millimeter Waves* **12**, 659–675; ITU-R P.840-7).

Valid for microwave and millimeter-wave frequencies `0 <= f <= 1 THz` and
temperatures `233 K <= T <= 333 K` (`-40 °C` to `+60 °C`). Evaluates
`epsilon(model, frequency, temperature)` with `frequency` in Hz and
`temperature` in K.
"""
struct WaterPermittivity <: AbstractDielectricModel
    convention::Symbol
    WaterPermittivity(; convention::Symbol=:exp_minus_iwt) =
        new(_check_time_convention(convention))
end

function epsilon(model::WaterPermittivity, frequency::Real, temperature::Real)
    f = Float64(frequency)
    T = Float64(temperature)
    (isfinite(f) && 0.0 <= f <= 1.0e12) ||
        throw(ArgumentError("WaterPermittivity frequency must be in [0, 1e12] Hz (got $frequency)"))
    (isfinite(T) && 233.0 <= T <= 333.15) ||
        throw(ArgumentError("WaterPermittivity temperature must be in [233, 333.15] K (got $temperature)"))
    f_ghz = f * 1.0e-9
    theta = 300.0 / T - 1.0
    eps_0 = 77.66 + 103.3 * theta
    eps_1 = 0.0671 * eps_0
    eps_2 = 3.52
    f_p = 20.20 - 146.4 * theta + 316.0 * theta * theta
    f_s = 39.8 * f_p
    r1 = f_ghz / f_p
    r2 = f_ghz / f_s
    d1 = 1.0 + r1 * r1
    d2 = 1.0 + r2 * r2
    a1 = eps_0 - eps_1
    a2 = eps_1 - eps_2
    eps_re = eps_2 + a1 / d1 + a2 / d2
    eps_loss = a1 * r1 / d1 + a2 * r2 / d2
    return _pack_permittivity(eps_re, eps_loss, model.convention)
end

"""
    MeissnerWentzWaterPermittivity(; salinity=0.0, convention=:exp_minus_iwt)

Double-Debye microwave permittivity model for pure and saline seawater of
Meissner & Wentz (2004, *IEEE Trans. Geosci. Remote Sens.* **42**(9),
1836–1849; 2012, *IEEE Trans. Geosci. Remote Sens.* **50**(8), 3004–3026),
including the published RSS Table 7 `d3 = -0.35594e-6` sign correction and
`b2` SST dependence.

Parameters:
- `salinity`: water salinity in PSU / ppt (`0 <= salinity <= 40`, default `0.0` for pure water)
- `convention`: `:exp_minus_iwt` (default) or `:exp_plus_iwt`

Valid for `0 < f <= 500 GHz` (`0 <= f <= 500 GHz` when `salinity == 0`),
`-30 °C <= T_c <= 45 °C` (`243.15 K <= T <= 318.15 K`; calibrated over `-25 °C` to
`40 °C` for pure water and `-2 °C` to `34 °C` for seawater).
"""
struct MeissnerWentzWaterPermittivity <: AbstractDielectricModel
    salinity::Float64
    convention::Symbol
    function MeissnerWentzWaterPermittivity(; salinity::Real=0.0,
            convention::Symbol=:exp_minus_iwt)
        s = Float64(salinity)
        (isfinite(s) && 0.0 <= s <= 40.0) ||
            throw(ArgumentError("salinity must be in [0, 40] PSU (got $salinity)"))
        return new(s, _check_time_convention(convention))
    end
end

function epsilon(model::MeissnerWentzWaterPermittivity, frequency::Real, temperature::Real)
    f = Float64(frequency)
    T = Float64(temperature)
    s = model.salinity
    (isfinite(f) && (s > 0.0 ? 0.0 < f <= 5.0e11 : 0.0 <= f <= 5.0e11)) ||
        throw(ArgumentError("MeissnerWentzWaterPermittivity frequency out of range (got $frequency Hz)"))
    sst = T - 273.15
    (isfinite(sst) && -30.0 <= sst <= 45.0) ||
        throw(ArgumentError("MeissnerWentzWaterPermittivity temperature must be in [243.15, 318.15] K (got $temperature K)"))
    f_ghz = f * 1.0e-9

    sst2 = sst * sst
    sst3 = sst2 * sst
    sst4 = sst3 * sst
    s2 = s * s

    # Pure water Debye parameters (Meissner & Wentz 2004/2012)
    e0 = (3.70886e4 - 8.2168e1 * sst) / (4.21854e2 + sst)
    e1 = 5.7230 + 2.2379e-2 * sst - 7.1237e-4 * sst2
    n1 = (45.0 + sst) / (5.0478 - 7.0315e-2 * sst + 6.0059e-4 * sst2)
    e2 = 3.6143 + 2.8841e-2 * sst
    n2 = (45.0 + sst) / (1.3652e-1 + 1.4825e-3 * sst + 2.4166e-4 * sst2)

    if s == 0.0
        e0s, e1s, e2s, n1s, n2s, sig = e0, e1, e2, n1, n2, 0.0
    else
        # Ionic conductivity [S/m] (Stogryn et al. / MW 2004-2012)
        sig35 = 2.903602 + 8.60700e-2 * sst + 4.738817e-4 * sst2 -
                2.9910e-6 * sst3 + 4.3047e-9 * sst4
        r15 = s * (37.5109 + 5.45216 * s + 1.4409e-2 * s2) /
              (1004.75 + 182.283 * s + s2)
        alpha0 = (6.9431 + 3.2841 * s - 9.9486e-2 * s2) /
                 (84.850 + 69.024 * s + s2)
        alpha1 = 49.843 - 0.2276 * s + 0.198e-2 * s2
        rtr15 = 1.0 + (sst - 15.0) * alpha0 / (alpha1 + sst)
        sig = sig35 * r15 * rtr15

        e0s = e0 * exp(-0.33330e-2 * s + 4.74868e-6 * s2)
        b1 = if sst <= 30.0
            1.0 + s * (0.23232e-2 - 0.79208e-4 * sst + 0.36764e-5 * sst2 -
                       0.35594e-6 * sst3 + 0.89795e-8 * sst4)
        else
            1.0 + s * (9.1873715e-4 + 1.5012396e-4 * (sst - 30.0))
        end
        n1s = n1 * b1
        e1s = e1 * exp(-6.28908e-3 * s + 1.76032e-4 * s2 - 9.22144e-5 * s * sst)
        b2 = 1.0 + s * (-1.99723e-2 + 0.5 * 1.81176e-4 * (sst + 30.0))
        n2s = n2 * b2
        e2s = e2 * (1.0 + s * (-2.04265e-3 + 1.57883e-4 * sst))
    end

    r1 = f_ghz / n1s
    r2 = f_ghz / n2s
    d1 = 1.0 + r1 * r1
    d2 = 1.0 + r2 * r2
    a1 = e0s - e1s
    a2 = e1s - e2s
    eps_re = e2s + a1 / d1 + a2 / d2
    cond_term = sig == 0.0 ? 0.0 : (17.97510 * sig / f_ghz)
    eps_loss = a1 * r1 / d1 + a2 * r2 / d2 + cond_term
    return _pack_permittivity(eps_re, eps_loss, model.convention)
end

"""
    TurnerKneifelCadedduWaterPermittivity(; convention=:exp_minus_iwt)

Double-Debye microwave permittivity model for pure and supercooled cloud liquid
water of Turner, Kneifel & Cadeddu (2016, *J. Atmos. Oceanic Technol.* **33**(1),
33–44). Valid for `0 <= f <= 500 GHz` and temperatures down to `-40 °C`
(`233.15 K <= T <= 333.15 K`).
"""
struct TurnerKneifelCadedduWaterPermittivity <: AbstractDielectricModel
    convention::Symbol
    TurnerKneifelCadedduWaterPermittivity(; convention::Symbol=:exp_minus_iwt) =
        new(_check_time_convention(convention))
end

function epsilon(model::TurnerKneifelCadedduWaterPermittivity,
        frequency::Real, temperature::Real)
    f = Float64(frequency)
    T = Float64(temperature)
    (isfinite(f) && 0.0 <= f <= 5.0e11) ||
        throw(ArgumentError("TurnerKneifelCadedduWaterPermittivity frequency must be in [0, 500] GHz (got $frequency Hz)"))
    (isfinite(T) && 233.15 <= T <= 333.15) ||
        throw(ArgumentError("TurnerKneifelCadedduWaterPermittivity temperature must be in [233.15, 333.15] K (got $temperature K)"))
    tempC = T - 273.15
    # Static permittivity (Hamelin et al. 1998; TKC 2016 Eq. 6)
    eps_s = 8.79144e1 - 4.04399e-1 * tempC + 9.58726e-4 * tempC^2 - 1.32802e-6 * tempC^3
    t_c = 1.342e2
    delta1 = 8.111e1 * exp(-4.434e-3 * tempC)
    tau1 = 1.302e-13 * exp(6.627e2 / (tempC + t_c))
    delta2 = 2.025 * exp(-1.073e-2 * tempC)
    tau2 = 1.012e-14 * exp(6.089e2 / (tempC + t_c))
    omega = 2π * f
    w1 = omega * tau1
    w2 = omega * tau2
    A1 = (tau1 * tau1 * delta1) / (1.0 + w1 * w1)
    A2 = (tau2 * tau2 * delta2) / (1.0 + w2 * w2)
    B1 = (tau1 * delta1) / (1.0 + w1 * w1)
    B2 = (tau2 * delta2) / (1.0 + w2 * w2)
    eps_re = eps_s - omega * omega * (A1 + A2)
    eps_loss = omega * (B1 + B2)
    return _pack_permittivity(eps_re, eps_loss, model.convention)
end
