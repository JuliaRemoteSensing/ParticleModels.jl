# ── Particle Orientation Distributions (Z-Y-Z Euler Angles α, β, γ) ──────────

"""
    AbstractOrientationDistribution

Abstract supertype for 3D particle orientation probability distributions over
Z-Y-Z Euler angles `(α, β, γ)` normalized with respect to the Haar measure
``\\int_0^{2\\pi}\\!d\\alpha \\int_0^\\pi\\!\\sin\\beta\\,d\\beta \\int_0^{2\\pi}\\!d\\gamma\\,p(\\alpha,\\beta,\\gamma) = 1``.

All subtypes are callable as `dist(α, β, γ)` so they can be passed directly to
`TransitionMatrices.orientation_average(𝐓, dist)`.
"""
abstract type AbstractOrientationDistribution end

"""
    orientation_pdf(dist::AbstractOrientationDistribution, alpha, beta, gamma) -> Float64

Evaluate the orientation probability density `p(α, β, γ)` at Z-Y-Z Euler angles
`(alpha, beta, gamma)` in radians.
"""
orientation_pdf(dist::AbstractOrientationDistribution, alpha::Real, beta::Real, gamma::Real) =
    throw(MethodError(orientation_pdf, (dist, alpha, beta, gamma)))

(dist::AbstractOrientationDistribution)(alpha::Real, beta::Real, gamma::Real) =
    orientation_pdf(dist, alpha, beta, gamma)

"""
    orientation_quadrature(dist::AbstractOrientationDistribution, n_beta::Integer;
                           n_alpha::Integer=1, n_gamma::Integer=1) -> (angles, weights)

Return discrete Z-Y-Z Euler-angle tuples `(α, β, γ)` and normalized positive
quadrature weights summing to `1.0`.
"""
function orientation_quadrature(dist::AbstractOrientationDistribution, n_beta::Integer;
        n_alpha::Integer=1, n_gamma::Integer=1)
    nb = Int(n_beta)
    na = Int(n_alpha)
    ng = Int(n_gamma)
    (nb >= 1 && na >= 1 && ng >= 1) ||
        throw(ArgumentError("n_beta, n_alpha, and n_gamma must all be >= 1"))
    dalpha = 2π / na
    dbeta = π / nb
    dgamma = 2π / ng
    angles = NTuple{3,Float64}[]
    weights = Float64[]
    sizehint!(angles, na * nb * ng)
    sizehint!(weights, na * nb * ng)
    for ia in 1:na
        a = (ia - 0.5) * dalpha
        for ib in 1:nb
            b = (ib - 0.5) * dbeta
            sb = sin(b)
            for ig in 1:ng
                g = (ig - 0.5) * dgamma
                w = orientation_pdf(dist, a, b, g) * sb * dalpha * dbeta * dgamma
                push!(angles, (a, b, g))
                push!(weights, w)
            end
        end
    end
    total = sum(weights)
    total > 0.0 || throw(ArgumentError("orientation quadrature produced zero total weight"))
    weights ./= total
    return angles, weights
end

"""
    RandomOrientation()

Uniform 3D random orientation distribution over SO(3):
``p(\\alpha, \\beta, \\gamma) = \\frac{1}{8\\pi^2}``.
"""
struct RandomOrientation <: AbstractOrientationDistribution end

orientation_pdf(::RandomOrientation, alpha::Real, beta::Real, gamma::Real) =
    (0.0 <= Float64(beta) <= π) ? inv(8.0 * π * π) : 0.0

"""
    FixedOrientation(alpha, beta, gamma)

Deterministic single particle orientation specified by Z-Y-Z Euler angles
`(alpha, beta, gamma)` in radians (`beta` is the polar tilt from `+z`).
"""
struct FixedOrientation <: AbstractOrientationDistribution
    alpha::Float64
    beta::Float64
    gamma::Float64
    function FixedOrientation(alpha::Real, beta::Real, gamma::Real)
        a, b, g = Float64(alpha), Float64(beta), Float64(gamma)
        (isfinite(a) && isfinite(b) && isfinite(g)) ||
            throw(ArgumentError("Euler angles must be finite"))
        (0.0 <= b <= π) || throw(ArgumentError("polar angle beta must lie in [0, π] (got $beta)"))
        return new(a, b, g)
    end
end

orientation_pdf(::FixedOrientation, alpha::Real, beta::Real, gamma::Real) =
    throw(ArgumentError("FixedOrientation is a Dirac delta distribution; use orientation_quadrature or FixedOrientation fields directly"))

function orientation_quadrature(dist::FixedOrientation, n_beta::Integer=1;
        n_alpha::Integer=1, n_gamma::Integer=1)
    (Int(n_beta) >= 1 && Int(n_alpha) >= 1 && Int(n_gamma) >= 1) ||
        throw(ArgumentError("n_beta, n_alpha, and n_gamma must all be >= 1"))
    return [(dist.alpha, dist.beta, dist.gamma)], [1.0]
end

"""
    GaussianCantingOrientation(mean_beta, sigma_beta)

Azimuthally uniform orientation distribution with Gaussian polar canting angle
`β ∈ [0, π]` centered at `mean_beta` (radians) with standard deviation
`sigma_beta > 0` (radians), normalized over ``[0, \\pi]`` with the
``\\sin\\beta`` Haar weight. Standard model for fluttering ice plates
(`mean_beta = 0`), falling raindrops, and horizontally aligned ice columns
(`mean_beta = π/2`).
"""
struct GaussianCantingOrientation <: AbstractOrientationDistribution
    mean_beta::Float64
    sigma_beta::Float64
    norm_factor::Float64
    function GaussianCantingOrientation(mean_beta::Real, sigma_beta::Real)
        mb = Float64(mean_beta)
        sb = Float64(sigma_beta)
        (isfinite(mb) && 0.0 <= mb <= π) ||
            throw(ArgumentError("mean_beta must lie in [0, π] (got $mean_beta)"))
        (isfinite(sb) && sb > 0.0) ||
            throw(ArgumentError("sigma_beta must be finite and positive (got $sigma_beta)"))
        # Simpson integration over active support [max(0, mb - 10*sb), min(π, mb + 10*sb)]
        lo = max(0.0, mb - 10.0 * sb)
        hi = min(π, mb + 10.0 * sb)
        n = 256
        h = (hi - lo) / n
        acc = 0.0
        inv2s2 = 0.5 / (sb * sb)
        @inbounds for i in 0:n
            b = lo + i * h
            w = (i == 0 || i == n) ? 1.0 : (isodd(i) ? 4.0 : 2.0)
            acc += w * exp(-(b - mb)^2 * inv2s2) * sin(b)
        end
        z = (h / 3.0) * acc
        z > 0.0 || throw(ArgumentError("GaussianCantingOrientation normalization underflowed"))
        return new(mb, sb, inv(4.0 * π * π * z))
    end
end

function orientation_pdf(dist::GaussianCantingOrientation, alpha::Real, beta::Real, gamma::Real)
    b = Float64(beta)
    (0.0 <= b <= π) || return 0.0
    d = (b - dist.mean_beta) / dist.sigma_beta
    return dist.norm_factor * exp(-0.5 * d * d)
end

function orientation_quadrature(dist::GaussianCantingOrientation, n_beta::Integer;
        n_alpha::Integer=1, n_gamma::Integer=1)
    nb = Int(n_beta)
    na = Int(n_alpha)
    ng = Int(n_gamma)
    (nb >= 1 && na >= 1 && ng >= 1) ||
        throw(ArgumentError("n_beta, n_alpha, and n_gamma must all be >= 1"))
    lo = max(0.0, dist.mean_beta - 8.0 * dist.sigma_beta)
    hi = min(π, dist.mean_beta + 8.0 * dist.sigma_beta)
    dalpha = 2π / na
    dbeta = (hi - lo) / nb
    dgamma = 2π / ng
    angles = NTuple{3,Float64}[]
    weights = Float64[]
    sizehint!(angles, na * nb * ng)
    sizehint!(weights, na * nb * ng)
    for ia in 1:na
        a = (ia - 0.5) * dalpha
        for ib in 1:nb
            b = lo + (ib - 0.5) * dbeta
            sb = sin(b)
            for ig in 1:ng
                g = (ig - 0.5) * dgamma
                w = orientation_pdf(dist, a, b, g) * sb * dalpha * dbeta * dgamma
                push!(angles, (a, b, g))
                push!(weights, w)
            end
        end
    end
    total = sum(weights)
    total > 0.0 || throw(ArgumentError("orientation quadrature produced zero total weight"))
    weights ./= total
    return angles, weights
end
