# ── Precipitation Hydrometeor Shapes: Beard–Chuang Raindrop & Conical Graupel ─

# Beard & Chuang (1987, JAS 44, 1509–1524) / Chuang & Beard (1990) equilibrium
# raindrop cosine shape coefficients c_n * 10^4 for n = 0..10.
# Smoothly transitions to a sphere below 0.666 mm (Ekelund et al. 2020, AMT 13).
const _BC_DIAMETERS_MM = (0.666, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0)
const _BC_COEFFS_E4 = (
    (   0.0,    0.0,     0.0,    0.0,   0.0,   0.0,   0.0,   0.0,   0.0,  0.0,  0.0),
    (-131.0, -120.0,  -376.0,  -96.0,  -4.0,  15.0,   5.0,   0.0,  -2.0,  0.0,  1.0),
    (-201.0, -172.0,  -567.0, -137.0,   3.0,  29.0,   8.0,  -2.0,  -4.0,  0.0,  1.0),
    (-282.0, -230.0,  -779.0, -175.0,  21.0,  46.0,  11.0,  -6.0,  -7.0,  0.0,  3.0),
    (-369.0, -285.0,  -998.0, -207.0,  48.0,  68.0,  13.0, -13.0, -10.0,  0.0,  5.0),
    (-458.0, -335.0, -1211.0, -227.0,  83.0,  89.0,  12.0, -21.0, -13.0,  1.0,  8.0),
    (-549.0, -377.0, -1421.0, -240.0, 126.0, 110.0,   9.0, -31.0, -16.0,  4.0, 11.0),
    (-644.0, -416.0, -1629.0, -246.0, 176.0, 131.0,   2.0, -44.0, -18.0,  9.0, 14.0),
    (-742.0, -454.0, -1837.0, -244.0, 234.0, 150.0,  -7.0, -58.0, -19.0, 15.0, 19.0),
    (-840.0, -480.0, -2034.0, -237.0, 297.0, 166.0, -21.0, -72.0, -19.0, 24.0, 23.0),
)

function _beard_chuang_coeffs(d_mm::Float64)
    if d_mm <= _BC_DIAMETERS_MM[1]
        return ntuple(_ -> 0.0, 11)
    elseif d_mm >= _BC_DIAMETERS_MM[end]
        return ntuple(i -> _BC_COEFFS_E4[end][i] * 1.0e-4, 11)
    end
    idx = 1
    for i in 1:(length(_BC_DIAMETERS_MM) - 1)
        if d_mm <= _BC_DIAMETERS_MM[i + 1]
            idx = i
            break
        end
    end
    t = (d_mm - _BC_DIAMETERS_MM[idx]) / (_BC_DIAMETERS_MM[idx + 1] - _BC_DIAMETERS_MM[idx])
    c0 = _BC_COEFFS_E4[idx]
    c1 = _BC_COEFFS_E4[idx + 1]
    return ntuple(i -> ((1.0 - t) * c0[i] + t * c1[i]) * 1.0e-4, 11)
end

"""
    BeardChuangRaindrop(equiv_radius; diameter_mm=nothing)

Axisymmetric equilibrium raindrop shape of Beard & Chuang (1987, *J. Atmos.
Sci.* **44**, 1509–1524) and Chuang & Beard (1990), parameterized by the
Chebyshev-cosine series

```math
r(\\theta) = r_0 \\left(1 + \\sum_{n=0}^{10} c_n \\cos(n\\theta)\\right)
```

where `θ = 0` is the top (`+z`) and `θ = π` is the flattened bottom (`-z`).
`equiv_radius` is the volume-equivalent sphere radius in the user's length unit
(defaults to meters, so `diameter_mm = 2000 * equiv_radius`; pass `diameter_mm`
explicitly if using millimeters or dimensionless coordinates).
"""
struct BeardChuangRaindrop <: AbstractParticleShape
    equiv_radius::Float64
    diameter_mm::Float64
    coeffs::NTuple{11,Float64}
    function BeardChuangRaindrop(equiv_radius::Real;
            diameter_mm::Union{Nothing,Real}=nothing)
        r0 = _require_positive("equiv_radius", equiv_radius)
        d_mm = isnothing(diameter_mm) ? (2000.0 * r0) : _require_positive("diameter_mm", diameter_mm)
        d_mm <= 9.0 + 1e-12 || throw(ArgumentError("BeardChuangRaindrop diameter_mm must be <= 9.0 mm (got $d_mm)"))
        coeffs = _beard_chuang_coeffs(d_mm)
        return new(r0, d_mm, coeffs)
    end
end

function radius_at(drop::BeardChuangRaindrop, theta::Real, phi::Real=0.0)
    # Beard & Chuang (1987) define θ_bc = 0 at the bottom (-z) and θ_bc = π at the top (+z);
    # convert standard polar angle θ (0 = +z top, π = -z bottom) via θ_bc = π - θ.
    th_bc = π - Float64(theta)
    s = 1.0
    @inbounds for n in 0:10
        s += drop.coeffs[n + 1] * cos(n * th_bc)
    end
    return max(1e-12 * drop.equiv_radius, drop.equiv_radius * s)
end

function contains(drop::BeardChuangRaindrop, x::Real, y::Real, z::Real)
    r = hypot(Float64(x), Float64(y), Float64(z))
    r == 0.0 && return true
    theta = acos(clamp(Float64(z) / r, -1.0, 1.0))
    return r <= radius_at(drop, theta)
end

function volume(drop::BeardChuangRaindrop)
    # Axisymmetric integral V = (2π/3) ∫_0^π r(θ)^3 sin(θ) dθ via Simpson rule
    n = 128
    h = π / n
    acc = 0.0
    for i in 0:n
        th = i * h
        w = (i == 0 || i == n) ? 1.0 : (isodd(i) ? 4.0 : 2.0)
        acc += w * radius_at(drop, th)^3 * sin(th)
    end
    return (2π / 3) * (h / 3) * acc
end

function surface_area(drop::BeardChuangRaindrop)
    # S = 2π ∫_0^π r(θ) sin(θ) sqrt(r(θ)^2 + r'(θ)^2) dθ
    n = 128
    h = π / n
    acc = 0.0
    for i in 0:n
        th = i * h
        w = (i == 0 || i == n) ? 1.0 : (isodd(i) ? 4.0 : 2.0)
        r = radius_at(drop, th)
        th_bc = π - th
        dr = 0.0
        @inbounds for k in 1:10
            dr += drop.equiv_radius * drop.coeffs[k + 1] * k * sin(k * th_bc)
        end
        acc += w * r * sin(th) * sqrt(r * r + dr * dr)
    end
    return 2π * (h / 3) * acc
end

function bounding_box(drop::BeardChuangRaindrop)
    rmax_xy = 0.0
    zmin = Inf
    zmax = -Inf
    for i in 0:180
        th = π * i / 180
        r = radius_at(drop, th)
        rxy = r * sin(th)
        z = r * cos(th)
        rxy > rmax_xy && (rmax_xy = rxy)
        z < zmin && (zmin = z)
        z > zmax && (zmax = z)
    end
    return ((-rmax_xy, -rmax_xy, zmin), (rmax_xy, rmax_xy, zmax))
end

function to_mesh(drop::BeardChuangRaindrop; resolution=:medium)
    ntheta, nphi = _resolution_counts(resolution)
    return _star_shaped_mesh((th, ph) -> radius_at(drop, th, ph), ntheta, nphi)
end

"""
    ConicalGraupel(radius, height)

Axisymmetric conical graupel / soft hailstone model (Wang 1982; Olson et al.
2016) consisting of a hemispherical base (`z ∈ [-radius, 0]`) joined smoothly
at the equator (`z = 0`) to a conical top (`z ∈ [0, height - radius]`). Requires
`height > radius`.
"""
struct ConicalGraupel <: AbstractParticleShape
    radius::Float64
    height::Float64
    cone_height::Float64
    function ConicalGraupel(radius::Real, height::Real)
        R = _require_positive("radius", radius)
        H = _require_positive("height", height)
        H > R || throw(ArgumentError("ConicalGraupel height ($H) must exceed base radius ($R)"))
        return new(R, H, H - R)
    end
end

function contains(g::ConicalGraupel, x::Real, y::Real, z::Real)
    xf, yf, zf = Float64(x), Float64(y), Float64(z)
    rho2 = xf * xf + yf * yf
    if zf < -g.radius || zf > g.cone_height
        return false
    elseif zf <= 0.0
        return rho2 + zf * zf <= g.radius^2
    else
        r_cone = g.radius * (1.0 - zf / g.cone_height)
        return rho2 <= r_cone * r_cone
    end
end

volume(g::ConicalGraupel) =
    (2 / 3) * π * g.radius^3 + (1 / 3) * π * g.radius^2 * g.cone_height

surface_area(g::ConicalGraupel) =
    2 * π * g.radius^2 + π * g.radius * hypot(g.radius, g.cone_height)

bounding_box(g::ConicalGraupel) =
    ((-g.radius, -g.radius, -g.radius), (g.radius, g.radius, g.cone_height))

function radius_at(g::ConicalGraupel, theta::Real, phi::Real=0.0)
    th = Float64(theta)
    ct = cos(th)
    if ct <= 0.0
        return g.radius
    end
    st = abs(sin(th))
    # Ray r*(st, ct) meets cone rho/R + z/Hc = 1 -> r = 1 / (st/R + ct/Hc)
    return 1.0 / (st / g.radius + ct / g.cone_height)
end

function to_mesh(g::ConicalGraupel; resolution=:medium)
    ntheta, nphi = _resolution_counts(resolution)
    return _star_shaped_mesh((th, ph) -> radius_at(g, th, ph), ntheta, nphi)
end
