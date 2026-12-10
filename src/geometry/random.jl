"""
    GaussianRandomSphere(r0; sigma=0.1, correlation_angle=pi/6, lmax=25,
        seed=1, normalize_volume=true)

Lognormal Gaussian random sphere generated from a real spherical-harmonic
expansion. This is an independent Julia implementation of the common
Gaussian-random-sphere model:

`r(theta, phi) = r0 / sqrt(1 + sigma^2) * exp(g(theta, phi))`.

The angular spectrum is damped by `correlation_angle`, and coefficients are
deterministic functions of `seed` so generated particles are reproducible.
"""
struct GaussianRandomSphere <: AbstractParticleShape
    r0::Float64
    sigma::Float64
    correlation_angle::Float64
    lmax::Int
    seed::Int
    normalize_volume::Bool
    normalization_scale::Float64
    spectral_weight_sum::Float64
    function GaussianRandomSphere(r0::Real; sigma::Real=0.1,
            correlation_angle::Real=pi / 6, lmax::Integer=25,
            seed::Integer=1, normalize_volume::Bool=true)
        r = _require_positive("r0", r0)
        sig = Float64(sigma)
        sig >= 0 || throw(ArgumentError("sigma must be non-negative"))
        angle = _require_positive("correlation_angle", correlation_angle)
        1 <= lmax <= 80 || throw(ArgumentError("lmax must be between 1 and 80"))
        lmax_int = Int(lmax)
        weight_sum = sum((2 * l + 1) * exp(-0.5 * l * (l + 1) * angle^2)
            for l in 1:lmax_int)
        trial = new(r, sig, angle, lmax_int, Int(seed), false, 1.0, weight_sum)
        scale = if normalize_volume
            target = 4 / 3 * pi * r^3
            raw = _raw_volume(trial)
            raw > 0 ? (target / raw)^(1 / 3) : 1.0
        else
            1.0
        end
        return new(r, sig, angle, lmax_int, Int(seed), normalize_volume, scale, weight_sum)
    end
end

function _hash01_grs(seed, l, m, channel)
    x = sin(17.2891 * seed + 43.1337 * l + 97.7193 * m + 11.131 * channel) *
        43758.5453123
    return x - floor(x)
end

function _normal_grs(seed, l, m, channel)
    u1 = max(_hash01_grs(seed, l, m, 2 * channel), 1e-12)
    u2 = _hash01_grs(seed, l, m, 2 * channel + 1)
    return sqrt(-2 * log(u1)) * cos(2pi * u2)
end

_logfactorial(n::Integer) = sum(log(float(k)) for k in 2:n; init=0.0)

function _associated_legendre(l::Int, m::Int, x::Float64)
    0 <= m <= l || throw(ArgumentError("need 0 <= m <= l"))
    x = clamp(x, -1.0, 1.0)
    pmm = 1.0
    if m > 0
        somx2 = sqrt(max(0.0, 1 - x * x))
        fact = 1.0
        for _ in 1:m
            pmm *= -fact * somx2
            fact += 2
        end
    end
    l == m && return pmm
    pmmp1 = x * (2 * m + 1) * pmm
    l == m + 1 && return pmmp1
    pll = 0.0
    p_lm2 = pmm
    p_lm1 = pmmp1
    for ll in (m + 2):l
        pll = ((2 * ll - 1) * x * p_lm1 - (ll + m - 1) * p_lm2) / (ll - m)
        p_lm2, p_lm1 = p_lm1, pll
    end
    return pll
end

function _real_spherical_harmonic_norm(l, m)
    base = sqrt((2 * l + 1) / (4pi) *
        exp(_logfactorial(l - m) - _logfactorial(l + m)))
    return m == 0 ? base : sqrt(2) * base
end

function _grs_spectral_amplitude(shape::GaussianRandomSphere, l, m)
    l == 0 && return 0.0
    beta = log1p(shape.sigma^2)
    damping = exp(-0.5 * l * (l + 1) * shape.correlation_angle^2)
    return sqrt(beta * 4pi * damping / shape.spectral_weight_sum)
end

function _grs_log_radius(shape::GaussianRandomSphere, theta, phi)
    x = cos(theta)
    total = 0.0
    for l in 1:shape.lmax
        for m in 0:l
            p = _associated_legendre(l, m, Float64(x))
            ynorm = _real_spherical_harmonic_norm(l, m)
            amp = _grs_spectral_amplitude(shape, l, m)
            a = amp * _normal_grs(shape.seed, l, m, 1)
            b = m == 0 ? 0.0 : amp * _normal_grs(shape.seed, l, m, 2)
            total += ynorm * p * (a * cos(m * phi) + b * sin(m * phi))
        end
    end
    return total
end

function _raw_radius_at(shape::GaussianRandomSphere, theta, phi)
    return shape.r0 / sqrt(1 + shape.sigma^2) *
        exp(_grs_log_radius(shape, theta, phi))
end

function _raw_volume(shape::GaussianRandomSphere; ntheta=max(48, 3 * shape.lmax),
        nphi=max(96, 6 * shape.lmax))
    dtheta = pi / ntheta
    dphi = 2pi / nphi
    total = 0.0
    for itheta in 1:ntheta
        theta = (itheta - 0.5) * dtheta
        sintheta = sin(theta)
        for iphi in 1:nphi
            phi = (iphi - 0.5) * dphi
            r = _raw_radius_at(shape, theta, phi)
            total += r^3 * sintheta
        end
    end
    return total * dtheta * dphi / 3
end

function _radius_scale(shape::GaussianRandomSphere)
    return shape.normalization_scale
end

"""
    radius_at(shape, theta, phi)

Radius of a star-shaped random sphere at polar angle `theta` and azimuth `phi`.
"""
radius_at(shape::GaussianRandomSphere, theta::Real, phi::Real) =
    _radius_scale(shape) * _raw_radius_at(shape, Float64(theta), Float64(phi))

function contains(shape::GaussianRandomSphere, x::Real, y::Real, z::Real)
    rho = sqrt(x * x + y * y + z * z)
    rho == 0 && return true
    theta = acos(clamp(z / rho, -1, 1))
    phi = atan(y, x)
    return rho <= radius_at(shape, theta, phi)
end

function surface_points(shape::GaussianRandomSphere; ntheta=48, nphi=96)
    points = Point3[]
    sizehint!(points, (ntheta + 1) * nphi)
    scale = _radius_scale(shape)
    for itheta in 0:ntheta
        theta = pi * itheta / ntheta
        st = sin(theta)
        ct = cos(theta)
        for iphi in 0:(nphi - 1)
            phi = 2pi * iphi / nphi
            r = scale * _raw_radius_at(shape, theta, phi)
            push!(points, (r * st * cos(phi), r * st * sin(phi), r * ct))
        end
    end
    return points
end

function to_mesh(shape::GaussianRandomSphere; resolution=:medium)
    ntheta, nphi = _resolution_counts(resolution)
    return SurfaceMesh(surface_points(shape; ntheta=ntheta, nphi=nphi),
        _latlon_faces(ntheta, nphi))
end

function volume(shape::GaussianRandomSphere)
    shape.normalize_volume && return 4 / 3 * pi * shape.r0^3
    return _raw_volume(shape)
end

surface_area(shape::GaussianRandomSphere) =
    _mesh_surface_area(to_mesh(shape; resolution=:medium))

function bounding_box(shape::GaussianRandomSphere)
    ntheta = max(32, min(96, 2 * shape.lmax))
    nphi = max(64, min(192, 4 * shape.lmax))
    return _bbox_from_points(surface_points(shape; ntheta=ntheta, nphi=nphi))
end

normal_vectors(shape::GaussianRandomSphere; ntheta=48, nphi=96) =
    [_normalize3(p) for p in surface_points(shape; ntheta=ntheta, nphi=nphi)]

function voxelize(shape::GaussianRandomSphere; dx::Real, padding::Real=0.0)
    dx = _require_positive("dx", dx)
    padding = Float64(padding)
    padding >= 0 || throw(ArgumentError("padding must be non-negative"))
    lo, hi = bounding_box(shape)
    xs = _axis_centers(lo[1], hi[1], dx, padding)
    ys = _axis_centers(lo[2], hi[2], dx, padding)
    zs = _axis_centers(lo[3], hi[3], dx, padding)
    mask = falses(length(xs), length(ys), length(zs))
    eps_grid = fill(ComplexF64(1 + 0im), size(mask))
    scale = _radius_scale(shape)
    @inbounds for ix in eachindex(xs), iy in eachindex(ys), iz in eachindex(zs)
        x, y, z = xs[ix], ys[iy], zs[iz]
        rho = sqrt(x * x + y * y + z * z)
        if rho == 0
            mask[ix, iy, iz] = true
        else
            theta = acos(clamp(z / rho, -1, 1))
            phi = atan(y, x)
            mask[ix, iy, iz] = rho <= scale * _raw_radius_at(shape, theta, phi)
        end
    end
    origin = (first(xs) - dx / 2, first(ys) - dx / 2, first(zs) - dx / 2)
    return VoxelGrid(xs, ys, zs, mask, eps_grid, dx, origin)
end

"""
    HarmonicCoefficient(l, m, cosine, sine=0)

Real spherical-harmonic coefficient for `RandomHarmonicParticle`.
"""
struct HarmonicCoefficient
    l::Int
    m::Int
    cosine::Float64
    sine::Float64
    function HarmonicCoefficient(l::Integer, m::Integer, cosine::Real, sine::Real=0.0)
        0 <= m <= l || throw(ArgumentError("need 0 <= m <= l"))
        return new(Int(l), Int(m), Float64(cosine), Float64(sine))
    end
end

"""
    RandomHarmonicParticle(r0; coefficients, lmax, sigma=0, seed=1)

Generic star-shaped particle represented by real spherical-harmonic
coefficients:

`r(theta,phi) = r0 * max(min_radius, 1 + sum a_lm Y_lm(theta,phi))`.

If `coefficients` is empty and `sigma > 0`, deterministic pseudo-random
coefficients are generated from `seed`.
"""
struct RandomHarmonicParticle <: AbstractParticleShape
    r0::Float64
    coefficients::Vector{HarmonicCoefficient}
    lmax::Int
    min_radius_fraction::Float64
end

function RandomHarmonicParticle(r0::Real; coefficients=HarmonicCoefficient[],
        lmax::Integer=8, sigma::Real=0.0, seed::Integer=1,
        min_radius_fraction::Real=0.05)
    radius = _require_positive("r0", r0)
    lmax_int = Int(lmax)
    coeffs = HarmonicCoefficient[coefficients...]
    if isempty(coeffs) && sigma > 0
        for l in 1:lmax_int, m in 0:l
            amp = Float64(sigma) / (1 + l)^1.25
            push!(coeffs, HarmonicCoefficient(l, m,
                amp * _normal_grs(seed, l, m, 11),
                m == 0 ? 0.0 : amp * _normal_grs(seed, l, m, 12)))
        end
    end
    minfrac = Float64(min_radius_fraction)
    0 < minfrac < 1 || throw(ArgumentError("min_radius_fraction must be between 0 and 1"))
    return RandomHarmonicParticle(radius, coeffs, lmax_int, minfrac)
end

function _harmonic_sum(coefficients, theta, phi)
    x = cos(theta)
    total = 0.0
    for c in coefficients
        p = _associated_legendre(c.l, c.m, Float64(x))
        ynorm = _real_spherical_harmonic_norm(c.l, c.m)
        total += ynorm * p * (c.cosine * cos(c.m * phi) + c.sine * sin(c.m * phi))
    end
    return total
end

radius_at(shape::RandomHarmonicParticle, theta::Real, phi::Real) =
    shape.r0 * max(shape.min_radius_fraction,
        1 + _harmonic_sum(shape.coefficients, Float64(theta), Float64(phi)))

function _star_surface_points(shape; ntheta=48, nphi=96)
    points = Point3[]
    sizehint!(points, (ntheta + 1) * nphi)
    for itheta in 0:ntheta
        theta = pi * itheta / ntheta
        st = sin(theta)
        ct = cos(theta)
        for iphi in 0:(nphi - 1)
            phi = 2pi * iphi / nphi
            r = radius_at(shape, theta, phi)
            push!(points, (r * st * cos(phi), r * st * sin(phi), r * ct))
        end
    end
    return points
end

function _star_volume(shape; ntheta=72, nphi=144)
    dtheta = pi / ntheta
    dphi = 2pi / nphi
    total = 0.0
    for itheta in 1:ntheta
        theta = (itheta - 0.5) * dtheta
        st = sin(theta)
        for iphi in 1:nphi
            phi = (iphi - 0.5) * dphi
            total += radius_at(shape, theta, phi)^3 * st
        end
    end
    return total * dtheta * dphi / 3
end

function _star_contains(shape, x, y, z)
    rho = sqrt(x * x + y * y + z * z)
    rho == 0 && return true
    theta = acos(clamp(z / rho, -1, 1))
    phi = atan(y, x)
    return rho <= radius_at(shape, theta, phi)
end

function _star_to_mesh(shape; resolution=:medium)
    ntheta, nphi = _resolution_counts(resolution)
    return SurfaceMesh(_star_surface_points(shape; ntheta=ntheta, nphi=nphi),
        _latlon_faces(ntheta, nphi))
end

contains(shape::RandomHarmonicParticle, x::Real, y::Real, z::Real) =
    _star_contains(shape, x, y, z)
surface_points(shape::RandomHarmonicParticle; ntheta=48, nphi=96) =
    _star_surface_points(shape; ntheta=ntheta, nphi=nphi)
to_mesh(shape::RandomHarmonicParticle; resolution=:medium) =
    _star_to_mesh(shape; resolution=resolution)
volume(shape::RandomHarmonicParticle) = _star_volume(shape)
surface_area(shape::RandomHarmonicParticle) =
    _mesh_surface_area(to_mesh(shape; resolution=:medium))
bounding_box(shape::RandomHarmonicParticle) =
    _bbox_from_points(surface_points(shape; ntheta=64, nphi=128))
normal_vectors(shape::RandomHarmonicParticle; ntheta=48, nphi=96) =
    [_normalize3(p) for p in surface_points(shape; ntheta=ntheta, nphi=nphi)]

"""
    RoughSpheroid(a, c; sigma=0.1, correlation_angle=pi/6, lmax=16, seed=1)

Spheroid with a correlated random radial roughness multiplier.
"""
struct RoughSpheroid <: AbstractParticleShape
    a::Float64
    c::Float64
    roughness::GaussianRandomSphere
end

function RoughSpheroid(a::Real, c::Real; sigma::Real=0.1,
        correlation_angle::Real=pi / 6, lmax::Integer=16, seed::Integer=1)
    aa = _require_positive("a", a)
    cc = _require_positive("c", c)
    rough = GaussianRandomSphere(1.0; sigma=sigma, correlation_angle=correlation_angle,
        lmax=lmax, seed=seed, normalize_volume=false)
    return RoughSpheroid(aa, cc, rough)
end

function _spheroid_ray_radius(a, c, theta, phi)
    st = sin(theta)
    ct = cos(theta)
    return inv(sqrt((st * cos(phi) / a)^2 + (st * sin(phi) / a)^2 + (ct / c)^2))
end

radius_at(shape::RoughSpheroid, theta::Real, phi::Real) =
    _spheroid_ray_radius(shape.a, shape.c, theta, phi) *
    radius_at(shape.roughness, theta, phi)

contains(shape::RoughSpheroid, x::Real, y::Real, z::Real) =
    _star_contains(shape, x, y, z)
surface_points(shape::RoughSpheroid; ntheta=48, nphi=96) =
    _star_surface_points(shape; ntheta=ntheta, nphi=nphi)
to_mesh(shape::RoughSpheroid; resolution=:medium) =
    _star_to_mesh(shape; resolution=resolution)
volume(shape::RoughSpheroid) = _star_volume(shape)
surface_area(shape::RoughSpheroid) =
    _mesh_surface_area(to_mesh(shape; resolution=:medium))
bounding_box(shape::RoughSpheroid) =
    _bbox_from_points(surface_points(shape; ntheta=64, nphi=128))
normal_vectors(shape::RoughSpheroid; ntheta=48, nphi=96) =
    [_normalize3(p) for p in surface_points(shape; ntheta=ntheta, nphi=nphi)]

"""
    RoughHexagonalPrism(basal_radius, height; sigma=0.1, correlation_angle=pi/6,
        lmax=16, seed=1)

Star-shaped rough approximation of a hexagonal prism. The base ray radius is
the intersection with the analytic hexagonal prism, multiplied by a correlated
random roughness field.
"""
struct RoughHexagonalPrism <: AbstractParticleShape
    basal_radius::Float64
    height::Float64
    roughness::GaussianRandomSphere
end

function RoughHexagonalPrism(basal_radius::Real, height::Real; sigma::Real=0.1,
        correlation_angle::Real=pi / 6, lmax::Integer=16, seed::Integer=1)
    radius = _require_positive("basal_radius", basal_radius)
    h = _require_positive("height", height)
    rough = GaussianRandomSphere(1.0; sigma=sigma, correlation_angle=correlation_angle,
        lmax=lmax, seed=seed, normalize_volume=false)
    return RoughHexagonalPrism(radius, h, rough)
end

function _hex_prism_ray_radius(radius, height, theta, phi)
    dx = sin(theta) * cos(phi)
    dy = sin(theta) * sin(phi)
    dz = cos(theta)
    limits = Float64[]
    abs(dz) > eps(Float64) && push!(limits, (height / 2) / abs(dz))
    abs(dx) > eps(Float64) && push!(limits, radius / abs(dx))
    denom = abs(dx) + sqrt(3) * abs(dy)
    denom > eps(Float64) && push!(limits, sqrt(3) * radius / denom)
    return minimum(limits)
end

radius_at(shape::RoughHexagonalPrism, theta::Real, phi::Real) =
    _hex_prism_ray_radius(shape.basal_radius, shape.height, Float64(theta), Float64(phi)) *
    radius_at(shape.roughness, theta, phi)

contains(shape::RoughHexagonalPrism, x::Real, y::Real, z::Real) =
    _star_contains(shape, x, y, z)
surface_points(shape::RoughHexagonalPrism; ntheta=48, nphi=96) =
    _star_surface_points(shape; ntheta=ntheta, nphi=nphi)
to_mesh(shape::RoughHexagonalPrism; resolution=:medium) =
    _star_to_mesh(shape; resolution=resolution)
volume(shape::RoughHexagonalPrism) = _star_volume(shape)
surface_area(shape::RoughHexagonalPrism) =
    _mesh_surface_area(to_mesh(shape; resolution=:medium))
bounding_box(shape::RoughHexagonalPrism) =
    _bbox_from_points(surface_points(shape; ntheta=64, nphi=128))
normal_vectors(shape::RoughHexagonalPrism; ntheta=48, nphi=96) =
    [_normalize3(p) for p in surface_points(shape; ntheta=ntheta, nphi=nphi)]
