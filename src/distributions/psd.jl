# ── Particle Size Distributions (PSD) for Atmospheric & Aerosol Optics ───────

"""
    AbstractSizeDistribution

Abstract supertype for particle size distributions `n(D)` (number concentration
per unit diameter interval, e.g. m⁻⁴ or cm⁻³ μm⁻¹). Subtypes implement
[`pdf`](@ref), [`cdf`](@ref), [`moment`](@ref), [`total_number`](@ref),
[`mean_diameter`](@ref), [`effective_radius`](@ref), and [`size_quadrature`](@ref).
"""
abstract type AbstractSizeDistribution end

# Pure-Julia erf (Abramowitz & Stegun 7.1.26, max error < 1.5e-7; zero extra deps)
function _approx_erf(x::Float64)
    sgn = x < 0.0 ? -1.0 : 1.0
    ax = abs(x)
    t = 1.0 / (1.0 + 0.3275911 * ax)
    poly = (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t +
            0.254829592) * t
    return sgn * (1.0 - poly * exp(-ax * ax))
end

# Regularized lower incomplete gamma P(a, x) for a > 0, x >= 0 (series / Lentz CF)
function _gammainc_p(a::Float64, x::Float64)
    isnan(x) && throw(ArgumentError("x must not be NaN"))
    x <= 0.0 && return 0.0
    isinf(x) && return 1.0
    if x < a + 1.0
        ap = a
        term = 1.0 / a
        acc = term
        for _ in 1:200
            ap += 1.0
            term *= x / ap
            acc += term
            abs(term) <= abs(acc) * 1e-14 && break
        end
        return clamp(acc * exp(-x + a * log(x) - _lanczos_lgamma(a)), 0.0, 1.0)
    else
        b = x + 1.0 - a
        c = 1.0e30
        d = 1.0 / b
        h = d
        for i in 1:200
            an = -i * (i - a)
            b += 2.0
            d = an * d + b
            abs(d) < 1e-30 && (d = 1e-30)
            c = b + an / c
            abs(c) < 1e-30 && (c = 1e-30)
            d = 1.0 / d
            del = d * c
            h *= del
            abs(del - 1.0) <= 1e-14 && break
        end
        q = exp(-x + a * log(x) - _lanczos_lgamma(a)) * h
        return clamp(1.0 - q, 0.0, 1.0)
    end
end

"""
    pdf(d::AbstractSizeDistribution, D::Real) -> Float64

Evaluate the number size distribution `n(D)` at diameter `D`.
"""
pdf(d::AbstractSizeDistribution, D::Real) = throw(MethodError(pdf, (d, D)))

"""
    cdf(d::AbstractSizeDistribution, D::Real) -> Float64

Return the normalized cumulative number fraction `∫_0^D n(x) dx / total_number(d)`.
"""
cdf(d::AbstractSizeDistribution, D::Real) = throw(MethodError(cdf, (d, D)))

"""
    moment(d::AbstractSizeDistribution, k::Real) -> Float64

Return the `k`-th raw moment ``M_k = \\int_0^\\infty D^k n(D)\\,dD``.
"""
moment(d::AbstractSizeDistribution, k::Real) = throw(MethodError(moment, (d, k)))

"""
    total_number(d::AbstractSizeDistribution) -> Float64

Return the total number concentration ``N_t = M_0 = \\int_0^\\infty n(D)\\,dD``.
"""
total_number(d::AbstractSizeDistribution) = moment(d, 0.0)

"""
    mean_diameter(d::AbstractSizeDistribution) -> Float64

Return the number-weighted mean diameter ``\\bar{D} = M_1 / M_0``.
"""
mean_diameter(d::AbstractSizeDistribution) = moment(d, 1.0) / moment(d, 0.0)

"""
    effective_radius(d::AbstractSizeDistribution) -> Float64

Return the Hansen–Travis effective radius ``r_{\\mathrm{eff}} = \\frac{1}{2} M_3 / M_2``.
"""
effective_radius(d::AbstractSizeDistribution) = 0.5 * moment(d, 3.0) / moment(d, 2.0)

"""
    size_quadrature(d::AbstractSizeDistribution, n::Integer; D_min, D_max) -> (diameters, weights)

Return `n` midpoint quadrature diameters and number weights `w_i = n(D_i) ΔD_i`
on `[D_min, D_max]` for integrating single-particle scattering properties
``\\langle C \\rangle = \\sum_i w_i C(D_i)``.
"""
function size_quadrature(d::AbstractSizeDistribution, n::Integer;
        D_min::Real, D_max::Real)
    ni = Int(n)
    ni >= 1 || throw(ArgumentError("n must be >= 1"))
    lo, hi = Float64(D_min), Float64(D_max)
    (isfinite(lo) && isfinite(hi) && 0.0 <= lo < hi) ||
        throw(ArgumentError("need 0 <= D_min < D_max (got [$D_min, $D_max])"))
    h = (hi - lo) / ni
    Ds = [lo + (i - 0.5) * h for i in 1:ni]
    ws = [pdf(d, D) * h for D in Ds]
    return Ds, ws
end

"""
    ExponentialPSD(N0, Lambda)

Exponential particle size distribution ``n(D) = N_0 \\exp(-\\Lambda D)``
(Marshall & Palmer 1948).
"""
struct ExponentialPSD <: AbstractSizeDistribution
    N0::Float64
    Lambda::Float64
    function ExponentialPSD(N0::Real, Lambda::Real)
        return new(_require_positive("N0", N0), _require_positive("Lambda", Lambda))
    end
end

"""
    marshall_palmer_psd(rain_rate_mm_h::Real) -> ExponentialPSD

Return the Marshall–Palmer (1948, *J. Meteor.* **5**, 165–166) raindrop
[`ExponentialPSD`](@ref) in SI units (`N0 = 8.0e6 m⁻⁴`, `Λ = 4100 R^{-0.21} m⁻¹`)
for rainfall rate `rain_rate_mm_h` in mm/h.
"""
function marshall_palmer_psd(rain_rate_mm_h::Real)
    R = _require_positive("rain_rate_mm_h", rain_rate_mm_h)
    return ExponentialPSD(8.0e6, 4100.0 * R^(-0.21))
end

pdf(d::ExponentialPSD, D::Real) = D < 0 ? 0.0 : d.N0 * exp(-d.Lambda * Float64(D))
cdf(d::ExponentialPSD, D::Real) = D <= 0 ? 0.0 : 1.0 - exp(-d.Lambda * Float64(D))

function moment(d::ExponentialPSD, k::Real)
    kf = Float64(k)
    (isfinite(kf) && kf > -1.0) || throw(ArgumentError("ExponentialPSD moment requires finite k > -1"))
    a = kf + 1.0
    return d.N0 * exp(_lanczos_lgamma(a) - a * log(d.Lambda))
end

"""
    GammaPSD(N0, mu, Lambda)

Modified gamma particle size distribution (Ulbrich 1983):
``n(D) = N_0 D^\\mu \\exp(-\\Lambda D)`` with shape parameter `mu > -1` and
slope parameter `Lambda > 0`.
"""
struct GammaPSD <: AbstractSizeDistribution
    N0::Float64
    mu::Float64
    Lambda::Float64
    function GammaPSD(N0::Real, mu::Real, Lambda::Real)
        n0 = _require_positive("N0", N0)
        m = Float64(mu)
        lam = _require_positive("Lambda", Lambda)
        (isfinite(m) && m > -1.0) || throw(ArgumentError("GammaPSD shape mu must be > -1 (got $mu)"))
        return new(n0, m, lam)
    end
end

function pdf(d::GammaPSD, D::Real)
    Df = Float64(D)
    Df < 0.0 && return 0.0
    if Df == 0.0
        return d.mu < 0.0 ? Inf : (d.mu == 0.0 ? d.N0 : 0.0)
    end
    return d.N0 * (Df^d.mu) * exp(-d.Lambda * Df)
end

cdf(d::GammaPSD, D::Real) = D <= 0 ? 0.0 : _gammainc_p(d.mu + 1.0, d.Lambda * Float64(D))

function moment(d::GammaPSD, k::Real)
    kf = Float64(k)
    (isfinite(kf) && d.mu + kf > -1.0) ||
        throw(ArgumentError("GammaPSD moment requires finite mu + k > -1"))
    a = d.mu + kf + 1.0
    return d.N0 * exp(_lanczos_lgamma(a) - a * log(d.Lambda))
end

"""
    LogNormalPSD(N_total, D_g, sigma_g)

Log-normal aerosol / cloud droplet size distribution:
``n(D) = \\frac{N_{\\mathrm{total}}}{\\sqrt{2\\pi}\\, D \\ln\\sigma_g} \\exp\\!\\left(-\\frac{(\\ln(D / D_g))^2}{2 (\\ln\\sigma_g)^2}\\right)``
with total number `N_total > 0`, geometric median diameter `D_g > 0`, and
geometric standard deviation `sigma_g > 1`.
"""
struct LogNormalPSD <: AbstractSizeDistribution
    N_total::Float64
    D_g::Float64
    sigma_g::Float64
    ln_sigma::Float64
    function LogNormalPSD(N_total::Real, D_g::Real, sigma_g::Real)
        nt = _require_positive("N_total", N_total)
        dg = _require_positive("D_g", D_g)
        sg = Float64(sigma_g)
        (isfinite(sg) && sg > 1.0) ||
            throw(ArgumentError("LogNormalPSD sigma_g must be > 1 (got $sigma_g)"))
        return new(nt, dg, sg, log(sg))
    end
end

function pdf(d::LogNormalPSD, D::Real)
    Df = Float64(D)
    Df <= 0.0 && return 0.0
    z = log(Df / d.D_g) / d.ln_sigma
    return d.N_total / (sqrt(2π) * Df * d.ln_sigma) * exp(-0.5 * z * z)
end

function cdf(d::LogNormalPSD, D::Real)
    Df = Float64(D)
    Df <= 0.0 && return 0.0
    z = log(Df / d.D_g) / (sqrt(2.0) * d.ln_sigma)
    return 0.5 * (1.0 + _approx_erf(z))
end

function moment(d::LogNormalPSD, k::Real)
    kf = Float64(k)
    isfinite(kf) || throw(ArgumentError("LogNormalPSD moment order k must be finite"))
    return d.N_total * (d.D_g^kf) * exp(0.5 * kf * kf * d.ln_sigma^2)
end
