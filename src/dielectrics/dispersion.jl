"""
    ColeColeModel(eps_s, eps_inf, f_relax, alpha; convention=:exp_minus_iwt)

Cole–Cole broadened relaxation model:
``\\varepsilon(f) = \\varepsilon_\\infty + \\frac{\\varepsilon_s - \\varepsilon_\\infty}{1 + (\\pm i f / f_{\\mathrm{relax}})^{1 - \\alpha}}``
with broadening parameter `0 <= alpha < 1` (`alpha == 0` reduces to
[`SingleDebyeModel`](@ref)).
"""
struct ColeColeModel <: AbstractDielectricModel
    eps_s::Float64
    eps_inf::Float64
    f_relax::Float64
    alpha::Float64
    convention::Symbol
    function ColeColeModel(eps_s::Real, eps_inf::Real, f_relax::Real, alpha::Real;
            convention::Symbol=:exp_minus_iwt)
        es, ei, fr, a = Float64(eps_s), Float64(eps_inf), Float64(f_relax), Float64(alpha)
        (isfinite(es) && es > 0) || throw(ArgumentError("eps_s must be finite and positive"))
        (isfinite(ei) && ei > 0) || throw(ArgumentError("eps_inf must be finite and positive"))
        es >= ei || throw(ArgumentError("eps_s ($es) must be >= eps_inf ($ei)"))
        (isfinite(fr) && fr > 0) || throw(ArgumentError("f_relax must be finite and positive"))
        (isfinite(a) && 0.0 <= a < 1.0) || throw(ArgumentError("alpha must lie in [0, 1)"))
        return new(es, ei, fr, a, _check_time_convention(convention))
    end
end

function epsilon(model::ColeColeModel, frequency::Real, temperature::Real)
    f = Float64(frequency)
    (isfinite(f) && f >= 0.0) || throw(ArgumentError("frequency must be finite and non-negative"))
    f == 0.0 && return ComplexF64(model.eps_s, 0.0)
    z = (ComplexF64(0.0, f / model.f_relax))^(1.0 - model.alpha)
    eps_plus = model.eps_inf + (model.eps_s - model.eps_inf) / (1.0 + z)
    return model.convention === :exp_plus_iwt ? eps_plus : conj(eps_plus)
end

"""
    HavriliakNegamiModel(eps_s, eps_inf, f_relax, alpha, beta; convention=:exp_minus_iwt)

Havriliak–Negami generalized dielectric relaxation model:
``\\varepsilon(f) = \\varepsilon_\\infty + \\frac{\\varepsilon_s - \\varepsilon_\\infty}{\\left[1 + (\\pm i f / f_{\\mathrm{relax}})^{1 - \\alpha}\\right]^\\beta}``
with `0 <= alpha < 1` and `0 < beta <= 1` (`beta == 1` reduces to
[`ColeColeModel`](@ref), `alpha == 0` reduces to Cole–Davidson).
"""
struct HavriliakNegamiModel <: AbstractDielectricModel
    eps_s::Float64
    eps_inf::Float64
    f_relax::Float64
    alpha::Float64
    beta::Float64
    convention::Symbol
    function HavriliakNegamiModel(eps_s::Real, eps_inf::Real, f_relax::Real,
            alpha::Real, beta::Real; convention::Symbol=:exp_minus_iwt)
        es, ei, fr = Float64(eps_s), Float64(eps_inf), Float64(f_relax)
        a, b = Float64(alpha), Float64(beta)
        (isfinite(es) && es > 0) || throw(ArgumentError("eps_s must be finite and positive"))
        (isfinite(ei) && ei > 0) || throw(ArgumentError("eps_inf must be finite and positive"))
        es >= ei || throw(ArgumentError("eps_s ($es) must be >= eps_inf ($ei)"))
        (isfinite(fr) && fr > 0) || throw(ArgumentError("f_relax must be finite and positive"))
        (isfinite(a) && 0.0 <= a < 1.0) || throw(ArgumentError("alpha must lie in [0, 1)"))
        (isfinite(b) && 0.0 < b <= 1.0) || throw(ArgumentError("beta must lie in (0, 1]"))
        return new(es, ei, fr, a, b, _check_time_convention(convention))
    end
end

function epsilon(model::HavriliakNegamiModel, frequency::Real, temperature::Real)
    f = Float64(frequency)
    (isfinite(f) && f >= 0.0) || throw(ArgumentError("frequency must be finite and non-negative"))
    f == 0.0 && return ComplexF64(model.eps_s, 0.0)
    z = (1.0 + (ComplexF64(0.0, f / model.f_relax))^(1.0 - model.alpha))^model.beta
    eps_plus = model.eps_inf + (model.eps_s - model.eps_inf) / z
    return model.convention === :exp_plus_iwt ? eps_plus : conj(eps_plus)
end

"""
    DrudeModel(eps_inf, f_p, gamma; convention=:exp_minus_iwt)

Free-electron Drude dispersion model for metals, plasmonic nanoparticles, and
conductive carbon:
``\\varepsilon(f) = \\varepsilon_\\infty - \\frac{f_p^2}{f(f \\pm i\\gamma)}``
(`+iγ` for `:exp_minus_iwt` default, `-iγ` for `:exp_plus_iwt`),
where `f_p` is the plasma frequency and `gamma` is the damping rate (both in Hz).
"""
struct DrudeModel <: AbstractDielectricModel
    eps_inf::Float64
    f_p::Float64
    gamma::Float64
    convention::Symbol
    function DrudeModel(eps_inf::Real, f_p::Real, gamma::Real;
            convention::Symbol=:exp_minus_iwt)
        ei, fp, g = Float64(eps_inf), Float64(f_p), Float64(gamma)
        (isfinite(ei) && ei > 0) || throw(ArgumentError("eps_inf must be finite and positive"))
        (isfinite(fp) && fp > 0) || throw(ArgumentError("f_p must be finite and positive"))
        (isfinite(g) && g >= 0) || throw(ArgumentError("gamma must be finite and non-negative"))
        return new(ei, fp, g, _check_time_convention(convention))
    end
end

function epsilon(model::DrudeModel, frequency::Real, temperature::Real)
    f = Float64(frequency)
    (isfinite(f) && f > 0.0) || throw(ArgumentError("DrudeModel requires strictly positive frequency"))
    # Under e^{+iωt}, ε = ε_∞ - f_p² / (f (f - i γ)) has Im(ε) <= 0
    eps_plus = model.eps_inf - (model.f_p^2) / (f * ComplexF64(f, -model.gamma))
    return model.convention === :exp_plus_iwt ? eps_plus : conj(eps_plus)
end

"""
    LorentzModel(eps_inf, oscillators; convention=:exp_minus_iwt)

Multi-oscillator Lorentz dispersion model for optical/IR dielectric resonances
and mineral dust vibrational bands:
``\\varepsilon(f) = \\varepsilon_\\infty + \\sum_k \\frac{S_k f_{0,k}^2}{f_{0,k}^2 - f^2 \\pm i f \\gamma_k}``,
where each element of `oscillators` is a tuple `(S_k, f0_k, gamma_k)` with
dimensionless strength `S_k >= 0`, resonant frequency `f0_k > 0` (Hz), and
damping `gamma_k >= 0` (Hz).
"""
struct LorentzModel <: AbstractDielectricModel
    eps_inf::Float64
    oscillators::Vector{NTuple{3,Float64}}
    convention::Symbol
    function LorentzModel(eps_inf::Real, oscillators; convention::Symbol=:exp_minus_iwt)
        ei = Float64(eps_inf)
        (isfinite(ei) && ei > 0) || throw(ArgumentError("eps_inf must be finite and positive"))
        oscs = NTuple{3,Float64}[]
        for osc in oscillators
            S, f0, g = Float64(osc[1]), Float64(osc[2]), Float64(osc[3])
            (isfinite(S) && S >= 0) || throw(ArgumentError("oscillator strength must be non-negative"))
            (isfinite(f0) && f0 > 0) || throw(ArgumentError("oscillator frequency must be positive"))
            (isfinite(g) && g >= 0) || throw(ArgumentError("oscillator damping must be non-negative"))
            push!(oscs, (S, f0, g))
        end
        return new(ei, oscs, _check_time_convention(convention))
    end
end

function epsilon(model::LorentzModel, frequency::Real, temperature::Real)
    f = Float64(frequency)
    (isfinite(f) && f >= 0.0) || throw(ArgumentError("frequency must be finite and non-negative"))
    acc = ComplexF64(model.eps_inf, 0.0)
    f2 = f * f
    for (S, f0, g) in model.oscillators
        f02 = f0 * f0
        denom = ComplexF64(f02 - f2, f * g)
        iszero(denom) && throw(DomainError(f, "undamped Lorentz oscillator resonance at f == $f0 Hz"))
        acc += (S * f02) / denom
    end
    return model.convention === :exp_plus_iwt ? acc : conj(acc)
end

"""
    DrudeLorentzModel(eps_inf, f_p, gamma_d, oscillators; convention=:exp_minus_iwt)

Combined Drude–Lorentz dispersion model pairing a free-electron [`DrudeModel`](@ref)
term with bound interband [`LorentzModel`](@ref) oscillators (e.g., noble metals,
soot, and optical-IR absorbing aerosols).
"""
struct DrudeLorentzModel <: AbstractDielectricModel
    drude::DrudeModel
    lorentz::LorentzModel
    function DrudeLorentzModel(eps_inf::Real, f_p::Real, gamma_d::Real, oscillators;
            convention::Symbol=:exp_minus_iwt)
        d = DrudeModel(eps_inf, f_p, gamma_d; convention=convention)
        l = LorentzModel(eps_inf, oscillators; convention=convention)
        return new(d, l)
    end
end

function epsilon(model::DrudeLorentzModel, frequency::Real, temperature::Real)
    return epsilon(model.drude, frequency, temperature) +
           epsilon(model.lorentz, frequency, temperature) -
           ComplexF64(model.drude.eps_inf, 0.0)
end

"""
    TabulatedPermittivity(frequencies, epsilons; log_frequency=false, clamp_bounds=false)

Tabulated complex relative permittivity interpolated over sorted `frequencies`
(in Hz). Suitable for loading published optical/IR refractive-index tables such
as Warren & Brandt (2008) ice, Segelstein (1981) water, OPAC aerosols, or
HITRAN databases.

Use `TabulatedPermittivity(wavelengths, refractive_indices; is_wavelength=true,
from_refractive_index=true)` to construct directly from wavelengths (in meters)
and complex refractive indices `m`.
"""
struct TabulatedPermittivity <: AbstractDielectricModel
    frequencies::Vector{Float64}
    epsilons::Vector{ComplexF64}
    log_frequency::Bool
    clamp_bounds::Bool
    function TabulatedPermittivity(xs::AbstractVector{<:Real},
            vals::AbstractVector{<:Number};
            is_wavelength::Bool=false,
            from_refractive_index::Bool=false,
            log_frequency::Bool=false,
            clamp_bounds::Bool=false)
        length(xs) == length(vals) ||
            throw(ArgumentError("frequency/wavelength and value vectors must have the same length"))
        length(xs) >= 2 ||
            throw(ArgumentError("TabulatedPermittivity requires at least 2 sample points"))
        c0 = 299792458.0
        freqs = Float64[]
        sizehint!(freqs, length(xs))
        for x in xs
            xf = Float64(x)
            (isfinite(xf) && (is_wavelength ? xf > 0.0 : xf >= 0.0)) ||
                throw(ArgumentError("invalid frequency/wavelength sample $x"))
            fc = is_wavelength ? (c0 / xf) : xf
            isfinite(fc) || throw(ArgumentError("wavelength $x overflows frequency conversion"))
            push!(freqs, fc)
        end
        eps_raw = ComplexF64[]
        sizehint!(eps_raw, length(vals))
        for v in vals
            vc = ComplexF64(v)
            (isfinite(real(vc)) && isfinite(imag(vc))) ||
                throw(ArgumentError("tabulated value $v must be finite"))
            ec = from_refractive_index ? (vc * vc) : vc
            (isfinite(real(ec)) && isfinite(imag(ec))) ||
                throw(ArgumentError("converted permittivity for $v is not finite"))
            push!(eps_raw, ec)
        end
        perm = sortperm(freqs)
        fs = freqs[perm]
        es = eps_raw[perm]
        for i in 2:length(fs)
            fs[i] > fs[i - 1] || throw(ArgumentError("frequencies must be strictly distinct"))
        end
        if log_frequency && fs[1] <= 0.0
            throw(ArgumentError("log_frequency=true requires strictly positive frequencies"))
        end
        return new(fs, es, Bool(log_frequency), Bool(clamp_bounds))
    end
end

function epsilon(model::TabulatedPermittivity, frequency::Real, temperature::Real)
    f = Float64(frequency)
    isfinite(f) || throw(ArgumentError("frequency must be finite"))
    fs = model.frequencies
    es = model.epsilons
    if f < fs[1] || f > fs[end]
        if model.clamp_bounds
            return f < fs[1] ? es[1] : es[end]
        end
        throw(ArgumentError("frequency $f Hz is outside tabulated range [$(fs[1]), $(fs[end])] Hz"))
    end
    idx = searchsortedlast(fs, f)
    idx == length(fs) && return es[end]
    f0, f1 = fs[idx], fs[idx + 1]
    t = model.log_frequency ?
        (log(f) - log(f0)) / (log(f1) - log(f0)) :
        (f - f0) / (f1 - f0)
    return (1.0 - t) * es[idx] + t * es[idx + 1]
end
