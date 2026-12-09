"""
    IcePermittivity(; convention=:exp_plus_iwt)

Frequency- and temperature-dependent complex relative permittivity of pure
hexagonal ice Ih using the microwave model of Mätzler (2006, *Thermal Microwave
Radiation: Applications for Remote Sensing*, Ch. 5, pp. 456–460; ITU-R P.527-6).

Valid for `10 MHz <= f <= 300 GHz` and `20 K <= T <= 273.16 K`. Evaluates
`epsilon(model, frequency, temperature)` with `frequency` in Hz and
`temperature` in K.
"""
struct IcePermittivity <: AbstractDielectricModel
    convention::Symbol
    IcePermittivity(; convention::Symbol=:exp_plus_iwt) =
        new(_check_time_convention(convention))
end

function epsilon(model::IcePermittivity, frequency::Real, temperature::Real)
    f = Float64(frequency)
    T = Float64(temperature)
    (isfinite(f) && 1.0e7 <= f <= 3.0e11) ||
        throw(ArgumentError("IcePermittivity frequency must be in [1e7, 3e11] Hz (got $frequency)"))
    (isfinite(T) && 20.0 <= T <= 273.16) ||
        throw(ArgumentError("IcePermittivity temperature must be in [20, 273.16] K (got $temperature)"))
    f_ghz = f * 1.0e-9
    theta = 300.0 / T - 1.0
    eps_re = 3.1884 + 9.1e-4 * (T - 273.0)
    alpha = (0.00504 + 0.0062 * theta) * exp(-22.1 * theta)
    e_b = exp(335.0 / T)
    beta_m = (0.0207 / T) * e_b / (e_b - 1.0)^2 + 1.16e-11 * f_ghz * f_ghz
    delta_beta = exp(-9.963 + 0.0372 * (T - 273.16))
    eps_loss = alpha / f_ghz + (beta_m + delta_beta) * f_ghz
    return _pack_permittivity(eps_re, eps_loss, model.convention)
end
