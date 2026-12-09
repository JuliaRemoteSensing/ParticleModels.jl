"""
    WaterPermittivity(; convention=:exp_plus_iwt)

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
    WaterPermittivity(; convention::Symbol=:exp_plus_iwt) =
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
