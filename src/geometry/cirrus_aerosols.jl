# ── Classic Cirrus & Aerosol Analytic Shapes (1:1 TransitionMatrices Bridges) ─

"""
    ChebyshevParticle(r0, epsilon, n)

Axisymmetric Chebyshev-deformed sphere (Wiscombe & Mugnai 1988) defined by

```math
r(\\theta) = r_0 \\bigl(1 + \\varepsilon \\cos(n\\theta)\\bigr)
```

with base radius `r0 > 0`, deformation `-1 < epsilon < 1`, and integer order
`n >= 1`. Maps directly to `TransitionMatrices.Chebyshev` when
`TransitionMatrices.jl` is loaded.
"""
struct ChebyshevParticle <: AbstractParticleShape
    r0::Float64
    epsilon::Float64
    n::Int
    function ChebyshevParticle(r0::Real, epsilon::Real, n::Integer)
        r = _require_positive("r0", r0)
        eps = Float64(epsilon)
        ni = Int(n)
        (isfinite(eps) && -1.0 < eps < 1.0) ||
            throw(ArgumentError("ChebyshevParticle epsilon must lie in (-1, 1) (got $epsilon)"))
        ni >= 1 || throw(ArgumentError("ChebyshevParticle order n must be >= 1"))
        return new(r, eps, ni)
    end
end

radius_at(c::ChebyshevParticle, theta::Real, phi::Real=0.0) =
    c.r0 * (1.0 + c.epsilon * cos(c.n * Float64(theta)))

function contains(c::ChebyshevParticle, x::Real, y::Real, z::Real)
    r = hypot(Float64(x), Float64(y), Float64(z))
    r == 0.0 && return true
    th = acos(clamp(Float64(z) / r, -1.0, 1.0))
    return r <= radius_at(c, th)
end

function volume(c::ChebyshevParticle)
    eps = c.epsilon
    n = c.n
    a = 1.0 + 1.5 * eps^2 * (4 * n^2 - 2) / (4 * n^2 - 1)
    if iseven(n)
        a -= 3.0 * eps * (1.0 + 0.25 * eps^2) / (n^2 - 1) + 0.25 * eps^3 / (9 * n^2 - 1)
    end
    return (4 / 3) * π * c.r0^3 * a
end

function surface_area(c::ChebyshevParticle)
    n_pts = max(128, 16 * c.n)
    h = π / n_pts
    acc = 0.0
    for i in 0:n_pts
        th = i * h
        w = (i == 0 || i == n_pts) ? 1.0 : (isodd(i) ? 4.0 : 2.0)
        r = radius_at(c, th)
        dr = -c.r0 * c.epsilon * c.n * sin(c.n * th)
        acc += w * r * sin(th) * sqrt(r * r + dr * dr)
    end
    return 2π * (h / 3) * acc
end

function bounding_box(c::ChebyshevParticle)
    rmax_xy = 0.0
    zmin = Inf
    zmax = -Inf
    n_pts = max(180, 16 * c.n)
    for i in 0:n_pts
        th = π * i / n_pts
        r = radius_at(c, th)
        rxy = r * sin(th)
        z = r * cos(th)
        rxy > rmax_xy && (rmax_xy = rxy)
        z < zmin && (zmin = z)
        z > zmax && (zmax = z)
    end
    return ((-rmax_xy, -rmax_xy, zmin), (rmax_xy, rmax_xy, zmax))
end

function to_mesh(c::ChebyshevParticle; resolution=:medium)
    ntheta, nphi = _resolution_counts(resolution)
    return _star_shaped_mesh((th, ph) -> radius_at(c, th, ph), ntheta, nphi)
end

# Pure-Julia Lanczos log-gamma (accuracy ~1e-15 across all x > 0, zero external deps)
function _lanczos_lgamma(x::Float64)
    x > 0.0 || throw(DomainError(x, "_lanczos_lgamma requires x > 0"))
    if x < 0.5
        return _lanczos_lgamma(x + 1.0) - log(x)
    end
    p = (
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    )
    z = x - 1.0
    acc = p[1]
    @inbounds for i in 2:9
        acc += p[i] / (z + (i - 1))
    end
    t = z + 7.5
    return 0.5 * log(2π) + (z + 0.5) * log(t) - t + log(acc)
end

"""
    SuperSpheroid(a, c, n)

4-fold symmetric (`D_4h`) super-spheroid scatterer (Lin & Bi 2018, *J. Geophys.
Res. Atmos.* **123**, 1391–1406) defined by

```math
\\left|\\frac{x}{a}\\right|^{2/n} + \\left|\\frac{y}{a}\\right|^{2/n} + \\left|\\frac{z}{c}\\right|^{2/n} = 1
```

where `a` is the equatorial semi-axis, `c` is the polar semi-axis, and `n > 0`
is the roundness exponent (`n = 1` reduces to an ordinary spheroid, `n = 2` is
a regular octahedron, `n > 2` is concave). Maps directly to
`TransitionMatrices.SuperSpheroid`.
"""
struct SuperSpheroid <: AbstractParticleShape
    a::Float64
    c::Float64
    n::Float64
    function SuperSpheroid(a::Real, c::Real, n::Real)
        return new(_require_positive("a", a), _require_positive("c", c),
            _require_positive("n", n))
    end
end

function contains(s::SuperSpheroid, x::Real, y::Real, z::Real)
    p = 2.0 / s.n
    return (abs(Float64(x)) / s.a)^p + (abs(Float64(y)) / s.a)^p + (abs(Float64(z)) / s.c)^p <= 1.0
end

function radius_at(s::SuperSpheroid, theta::Real, phi::Real)
    st, ct = sin(Float64(theta)), cos(Float64(theta))
    sp, cp = sin(Float64(phi)), cos(Float64(phi))
    u1 = abs(st * cp) / s.a
    u2 = abs(st * sp) / s.a
    u3 = abs(ct) / s.c
    umax = max(u1, u2, u3)
    umax == 0.0 && return 0.0
    p = 2.0 / s.n
    norm_p = umax * ((u1 / umax)^p + (u2 / umax)^p + (u3 / umax)^p)^(1.0 / p)
    return 1.0 / norm_p
end

function volume(s::SuperSpheroid)
    # Exact superquadric volume: V = (2/3) a^2 c n^2 * B(n/2, n/2) * B(n, n/2)
    h = 0.5 * s.n
    log_b1 = 2.0 * _lanczos_lgamma(h) - _lanczos_lgamma(s.n)
    log_b2 = _lanczos_lgamma(s.n) + _lanczos_lgamma(h) - _lanczos_lgamma(1.5 * s.n)
    return (2.0 / 3.0) * s.a^2 * s.c * s.n^2 * exp(log_b1 + log_b2)
end

function surface_area(s::SuperSpheroid)
    return _mesh_surface_area(to_mesh(s; resolution=:medium))
end

bounding_box(s::SuperSpheroid) = ((-s.a, -s.a, -s.c), (s.a, s.a, s.c))

function to_mesh(s::SuperSpheroid; resolution=:medium)
    ntheta, nphi = _resolution_counts(resolution)
    return _star_shaped_mesh((th, ph) -> radius_at(s, th, ph), ntheta, nphi)
end

"""
    HexagonalBullet(basal_radius, column_length, tip_length)

Single regular hexagonal bullet ice crystal consisting of a hexagonal column
(`z ∈ [-column_length/2, column_length/2]`) of circumradius `basal_radius`
capped by a hexagonal pyramid of height `tip_length` (`z ∈ [column_length/2,
column_length/2 + tip_length]`). Maps directly to `TransitionMatrices.Bullet(6, ...)`.
"""
struct HexagonalBullet <: AbstractParticleShape
    basal_radius::Float64
    column_length::Float64
    tip_length::Float64
    function HexagonalBullet(basal_radius::Real, column_length::Real, tip_length::Real)
        a = _require_positive("basal_radius", basal_radius)
        lc = _require_positive("column_length", column_length)
        tl = Float64(tip_length)
        (isfinite(tl) && tl >= 0.0) || throw(ArgumentError("tip_length must be non-negative"))
        return new(a, lc, tl)
    end
end

function contains(b::HexagonalBullet, x::Real, y::Real, z::Real)
    xf, yf, zf = Float64(x), Float64(y), Float64(z)
    zb = -0.5 * b.column_length
    zp = 0.5 * b.column_length
    za = zp + b.tip_length
    if zf < zb || zf > za
        return false
    elseif zf <= zp || b.tip_length == 0.0
        return _in_hex_section(xf, yf, b.basal_radius)
    else
        scale = 1.0 - (zf - zp) / b.tip_length
        return _in_hex_section(xf, yf, b.basal_radius * scale)
    end
end

function volume(b::HexagonalBullet)
    a_hex = 1.5 * sqrt(3.0) * b.basal_radius^2
    return a_hex * (b.column_length + b.tip_length / 3.0)
end

function surface_area(b::HexagonalBullet)
    a = b.basal_radius
    a_hex = 1.5 * sqrt(3.0) * a^2
    apothem = 0.5 * sqrt(3.0) * a
    slant = hypot(apothem, b.tip_length)
    return a_hex + 6.0 * a * b.column_length + 3.0 * a * slant
end

function bounding_box(b::HexagonalBullet)
    a = b.basal_radius
    ap = 0.5 * sqrt(3.0) * a
    return ((-a, -ap, -0.5 * b.column_length), (a, ap, 0.5 * b.column_length + b.tip_length))
end

function to_mesh(b::HexagonalBullet; resolution=:medium)
    a = b.basal_radius
    zb = -0.5 * b.column_length
    zp = 0.5 * b.column_length
    za = zp + b.tip_length
    verts = Point3[]
    for k in 0:5
        ang = k * π / 3
        push!(verts, (a * cos(ang), a * sin(ang), zb))
    end
    for k in 0:5
        ang = k * π / 3
        push!(verts, (a * cos(ang), a * sin(ang), zp))
    end
    push!(verts, (0.0, 0.0, zb)) # 13: bottom center
    push!(verts, (0.0, 0.0, za)) # 14: tip apex
    faces = NTuple{3,Int}[]
    for k in 1:6
        kn = k == 6 ? 1 : k + 1
        push!(faces, (13, kn, k))              # bottom base
        push!(faces, (k, kn, 6 + kn))          # side quad tri 1
        push!(faces, (k, 6 + kn, 6 + k))       # side quad tri 2
        push!(faces, (6 + k, 6 + kn, 14))      # pyramid cap
    end
    return SurfaceMesh(verts, faces)
end

"""
    HollowHexagonalColumn(basal_radius, height; cavity_depth=0.25*height)

Classic cirrus hollow hexagonal ice column (Yang et al. 2013) with symmetric
hexagonal pyramidal cavities of depth `cavity_depth` (`0 <= cavity_depth < height/2`)
carved into both basal ends.
"""
struct HollowHexagonalColumn <: AbstractParticleShape
    basal_radius::Float64
    height::Float64
    cavity_depth::Float64
    function HollowHexagonalColumn(basal_radius::Real, height::Real;
            cavity_depth::Real=0.25 * Float64(height))
        a = _require_positive("basal_radius", basal_radius)
        h = _require_positive("height", height)
        cd = Float64(cavity_depth)
        (isfinite(cd) && 0.0 <= cd < 0.5 * h) ||
            throw(ArgumentError("cavity_depth must satisfy 0 <= cavity_depth < height/2"))
        return new(a, h, cd)
    end
end

function contains(c::HollowHexagonalColumn, x::Real, y::Real, z::Real)
    xf, yf, zf = Float64(x), Float64(y), Float64(z)
    half_h = 0.5 * c.height
    abs(zf) <= half_h || return false
    _in_hex_section(xf, yf, c.basal_radius) || return false
    c.cavity_depth == 0.0 && return true
    dist_end = half_h - abs(zf)
    if dist_end < c.cavity_depth
        r_cav = c.basal_radius * (1.0 - dist_end / c.cavity_depth)
        return !_in_hex_strict(xf, yf, r_cav)
    end
    return true
end

function volume(c::HollowHexagonalColumn)
    a_hex = 1.5 * sqrt(3.0) * c.basal_radius^2
    return a_hex * (c.height - (2.0 / 3.0) * c.cavity_depth)
end

function surface_area(c::HollowHexagonalColumn)
    a = c.basal_radius
    apothem = 0.5 * sqrt(3.0) * a
    slant = hypot(apothem, c.cavity_depth)
    return 6.0 * a * c.height + 6.0 * a * slant
end

function bounding_box(c::HollowHexagonalColumn)
    a = c.basal_radius
    ap = 0.5 * sqrt(3.0) * a
    return ((-a, -ap, -0.5 * c.height), (a, ap, 0.5 * c.height))
end

function to_mesh(c::HollowHexagonalColumn; resolution=:medium)
    a = c.basal_radius
    hh = 0.5 * c.height
    verts = Point3[]
    for k in 0:5
        ang = k * π / 3
        push!(verts, (a * cos(ang), a * sin(ang), -hh))
    end
    for k in 0:5
        ang = k * π / 3
        push!(verts, (a * cos(ang), a * sin(ang), hh))
    end
    push!(verts, (0.0, 0.0, -hh + c.cavity_depth)) # 13: bottom cavity apex
    push!(verts, (0.0, 0.0,  hh - c.cavity_depth)) # 14: top cavity apex
    faces = NTuple{3,Int}[]
    for k in 1:6
        kn = k == 6 ? 1 : k + 1
        push!(faces, (13, kn, k))              # bottom cavity face
        push!(faces, (k, kn, 6 + kn))          # side quad tri 1
        push!(faces, (k, 6 + kn, 6 + k))       # side quad tri 2
        push!(faces, (6 + k, 6 + kn, 14))      # top cavity face
    end
    return SurfaceMesh(verts, faces)
end

"""
    Bipyramid(sides, edge_length, half_height)

Regular `sides`-gonal symmetric bipyramid centered on the origin (e.g., regular
octahedron for `sides = 4` with `half_height = edge_length / √2`, hexagonal ice
bipyramid for `sides = 6`): equatorial regular `sides`-gon of side length
`edge_length` in `z = 0` (one vertex at `φ = 0`), with apexes at `z = ±half_height`.
"""
struct Bipyramid <: AbstractParticleShape
    sides::Int
    edge_length::Float64
    half_height::Float64
    function Bipyramid(sides::Integer, edge_length::Real, half_height::Real)
        n = Int(sides)
        n >= 3 || throw(ArgumentError("Bipyramid requires sides >= 3"))
        return new(n, _require_positive("edge_length", edge_length),
            _require_positive("half_height", half_height))
    end
end

Bipyramid(edge_length::Real, half_height::Real) = Bipyramid(6, edge_length, half_height)

function _in_ngon_xy(x::Float64, y::Float64, n::Int, apothem::Float64)
    φ = mod(mod2pi(atan(y, x)), 2π / n)
    return hypot(x, y) <= apothem / cos(abs(φ - π / n))
end

function contains(s::Bipyramid, x::Real, y::Real, z::Real)
    az = abs(Float64(z))
    az <= s.half_height || return false
    b = 0.5 * s.edge_length / tan(π / s.sides)
    beff = b * (1.0 - az / s.half_height)
    return _in_ngon_xy(Float64(x), Float64(y), s.sides, beff)
end

function volume(s::Bipyramid)
    base_area = (s.sides * s.edge_length^2) / (4.0 * tan(π / s.sides))
    return (2.0 * base_area * s.half_height) / 3.0
end

function surface_area(s::Bipyramid)
    b = 0.5 * s.edge_length / tan(π / s.sides)
    slant = hypot(b, s.half_height)
    return s.sides * s.edge_length * slant
end

function _ngon_xy_extrema(n::Int, Rc::Float64)
    xmin = Inf; xmax = -Inf; ymin = Inf; ymax = -Inf
    for k in 0:(n - 1)
        ang = 2π * k / n
        x = Rc * cos(ang); y = Rc * sin(ang)
        x < xmin && (xmin = x); x > xmax && (xmax = x)
        y < ymin && (ymin = y); y > ymax && (ymax = y)
    end
    return xmin, xmax, ymin, ymax
end

function bounding_box(s::Bipyramid)
    Rc = 0.5 * s.edge_length / sin(π / s.sides)
    xmin, xmax, ymin, ymax = _ngon_xy_extrema(s.sides, Rc)
    return ((xmin, ymin, -s.half_height), (xmax, ymax, s.half_height))
end

function to_mesh(s::Bipyramid; resolution=:medium)
    n = s.sides
    Rc = 0.5 * s.edge_length / sin(π / n)
    verts = Point3[(Rc * cos(2π * k / n), Rc * sin(2π * k / n), 0.0) for k in 0:(n - 1)]
    push!(verts, (0.0, 0.0, s.half_height))  # n + 1: top apex
    push!(verts, (0.0, 0.0, -s.half_height)) # n + 2: bottom apex
    faces = NTuple{3,Int}[]
    for k in 1:n
        kn = k == n ? 1 : k + 1
        push!(faces, (k, kn, n + 1))
        push!(faces, (kn, k, n + 2))
    end
    return SurfaceMesh(verts, faces)
end

"""
    Droxtal(sides, edge_length, cap_edge_length, shaft_half_height, total_half_height)
    Droxtal(edge_length, cap_edge_length, shaft_half_height, total_half_height)

Symmetric faceted `sides`-fold atmospheric ice droxtal (default `sides = 6` for
the classic 20-faced Yang et al. 2003 cirrus droxtal): equatorial vertical shaft
spanning `z ∈ [-shaft_half_height, shaft_half_height]` with side length
`edge_length`, bounded above and below by pyramidal frusta tapering to flat caps
of side length `cap_edge_length` (`0 < cap_edge_length < edge_length`) at
`z = ±total_half_height`.
"""
struct Droxtal <: AbstractParticleShape
    sides::Int
    edge_length::Float64
    cap_edge_length::Float64
    shaft_half_height::Float64
    total_half_height::Float64
    function Droxtal(sides::Integer, edge_length::Real, cap_edge_length::Real,
            shaft_half_height::Real, total_half_height::Real)
        n = Int(sides)
        n >= 3 || throw(ArgumentError("Droxtal requires sides >= 3"))
        a = _require_positive("edge_length", edge_length)
        ac = _require_positive("cap_edge_length", cap_edge_length)
        ac < a || throw(ArgumentError("Droxtal requires cap_edge_length < edge_length"))
        hs = Float64(shaft_half_height)
        (isfinite(hs) && hs >= 0.0) || throw(ArgumentError("Droxtal requires shaft_half_height >= 0"))
        ht = _require_positive("total_half_height", total_half_height)
        ht > hs || throw(ArgumentError("Droxtal requires total_half_height > shaft_half_height"))
        return new(n, a, ac, hs, ht)
    end
end

Droxtal(edge_length::Real, cap_edge_length::Real, shaft_half_height::Real, total_half_height::Real) =
    Droxtal(6, edge_length, cap_edge_length, shaft_half_height, total_half_height)

function contains(s::Droxtal, x::Real, y::Real, z::Real)
    az = abs(Float64(z))
    az <= s.total_half_height || return false
    b_eq = 0.5 * s.edge_length / tan(π / s.sides)
    b_cap = 0.5 * s.cap_edge_length / tan(π / s.sides)
    beff = az <= s.shaft_half_height ? b_eq :
           b_eq + (b_cap - b_eq) * ((az - s.shaft_half_height) / (s.total_half_height - s.shaft_half_height))
    return _in_ngon_xy(Float64(x), Float64(y), s.sides, beff)
end

function volume(s::Droxtal)
    c_n = s.sides / (4.0 * tan(π / s.sides))
    A_eq = c_n * s.edge_length^2
    A_cap = c_n * s.cap_edge_length^2
    h_fr = s.total_half_height - s.shaft_half_height
    return 2.0 * A_eq * s.shaft_half_height + 2.0 * (h_fr / 3.0) * (A_eq + A_cap + sqrt(A_eq * A_cap))
end

function surface_area(s::Droxtal)
    n = s.sides
    c_n = n / (4.0 * tan(π / n))
    b_eq = 0.5 * s.edge_length / tan(π / n)
    b_cap = 0.5 * s.cap_edge_length / tan(π / n)
    slant = hypot(b_eq - b_cap, s.total_half_height - s.shaft_half_height)
    return 2.0 * c_n * s.cap_edge_length^2 +
           n * s.edge_length * (2.0 * s.shaft_half_height) +
           n * (s.edge_length + s.cap_edge_length) * slant
end

function bounding_box(s::Droxtal)
    Rc = 0.5 * s.edge_length / sin(π / s.sides)
    xmin, xmax, ymin, ymax = _ngon_xy_extrema(s.sides, Rc)
    return ((xmin, ymin, -s.total_half_height), (xmax, ymax, s.total_half_height))
end

function to_mesh(s::Droxtal; resolution=:medium)
    n = s.sides
    Rc = 0.5 * s.edge_length / sin(π / n)
    Rc_c = 0.5 * s.cap_edge_length / sin(π / n)
    hs, ht = s.shaft_half_height, s.total_half_height
    verts = Point3[]
    faces = NTuple{3,Int}[]
    if hs > 0.0
        # 4 distinct rings: bottom cap (1..n), bottom shoulder (n+1..2n), top shoulder (2n+1..3n), top cap (3n+1..4n)
        for (r, z) in ((Rc_c, -ht), (Rc, -hs), (Rc, hs), (Rc_c, ht))
            for k in 0:(n - 1)
                ang = 2π * k / n
                push!(verts, (r * cos(ang), r * sin(ang), z))
            end
        end
        push!(verts, (0.0, 0.0, -ht)) # 4n + 1: bottom cap center
        push!(verts, (0.0, 0.0,  ht)) # 4n + 2: top cap center
        for k in 1:n
            kn = k == n ? 1 : k + 1
            push!(faces, (4n + 1, kn, k))                                              # bottom cap
            push!(faces, (k, kn, n + kn));       push!(faces, (k, n + kn, n + k))      # bottom frustum
            push!(faces, (n + k, n + kn, 2n + kn)); push!(faces, (n + k, 2n + kn, 2n + k)) # shaft
            push!(faces, (2n + k, 2n + kn, 3n + kn)); push!(faces, (2n + k, 3n + kn, 3n + k)) # top frustum
            push!(faces, (3n + k, 3n + kn, 4n + 2))                                    # top cap
        end
    else
        # 3 rings when hs == 0: share a single equatorial ring (n+1..2n) so the mesh is a closed 2-manifold!
        for (r, z) in ((Rc_c, -ht), (Rc, 0.0), (Rc_c, ht))
            for k in 0:(n - 1)
                ang = 2π * k / n
                push!(verts, (r * cos(ang), r * sin(ang), z))
            end
        end
        push!(verts, (0.0, 0.0, -ht)) # 3n + 1: bottom cap center
        push!(verts, (0.0, 0.0,  ht)) # 3n + 2: top cap center
        for k in 1:n
            kn = k == n ? 1 : k + 1
            push!(faces, (3n + 1, kn, k))                                              # bottom cap
            push!(faces, (k, kn, n + kn));         push!(faces, (k, n + kn, n + k))    # bottom frustum
            push!(faces, (n + k, n + kn, 2n + kn)); push!(faces, (n + k, 2n + kn, 2n + k)) # top frustum
            push!(faces, (2n + k, 2n + kn, 3n + 2))                                    # top cap
        end
    end
    return SurfaceMesh(verts, faces)
end
