"""
    Sphere(radius)

Sphere centered at the origin.
"""
struct Sphere <: AbstractParticleShape
    radius::Float64
    Sphere(radius::Real) = new(_require_positive("sphere radius", radius))
end

"""
    Spheroid(a, c)

Axisymmetric ellipsoid with equatorial radius `a` and polar radius `c`.
"""
struct Spheroid <: AbstractParticleShape
    a::Float64
    c::Float64
    function Spheroid(a::Real, c::Real)
        return new(_require_positive("spheroid a", a), _require_positive("spheroid c", c))
    end
end

"""
    Ellipsoid(a, b, c)

Triaxial ellipsoid centered at the origin.
"""
struct Ellipsoid <: AbstractParticleShape
    a::Float64
    b::Float64
    c::Float64
    function Ellipsoid(a::Real, b::Real, c::Real)
        return new(_require_positive("ellipsoid a", a),
            _require_positive("ellipsoid b", b),
            _require_positive("ellipsoid c", c))
    end
end

"""
    Cylinder(radius, height)

Circular cylinder aligned with the z axis.
"""
struct Cylinder <: AbstractParticleShape
    radius::Float64
    height::Float64
    function Cylinder(radius::Real, height::Real)
        return new(_require_positive("cylinder radius", radius),
            _require_positive("cylinder height", height))
    end
end

"""
    HexagonalPrism(basal_radius, height)

Regular hexagonal prism aligned with the z axis. `basal_radius` is the
circumradius of the hexagonal basal face.
"""
struct HexagonalPrism <: AbstractParticleShape
    basal_radius::Float64
    height::Float64
    function HexagonalPrism(basal_radius::Real, height::Real)
        return new(_require_positive("hexagonal prism basal_radius", basal_radius),
            _require_positive("hexagonal prism height", height))
    end
end

contains(s::Sphere, x::Real, y::Real, z::Real) =
    x * x + y * y + z * z <= s.radius^2

contains(s::Spheroid, x::Real, y::Real, z::Real) =
    (x * x + y * y) / s.a^2 + z * z / s.c^2 <= 1

contains(s::Ellipsoid, x::Real, y::Real, z::Real) =
    x * x / s.a^2 + y * y / s.b^2 + z * z / s.c^2 <= 1

contains(s::Cylinder, x::Real, y::Real, z::Real) =
    x * x + y * y <= s.radius^2 && abs(z) <= s.height / 2

function _in_hex_section(x::Float64, y::Float64, r::Float64)
    # Regular hexagon with circumradius r and vertices at phi = k*pi/3
    ax = abs(x)
    ay = abs(y)
    apothem = 0.5 * sqrt(3.0) * r
    return ay <= apothem && (0.5 * sqrt(3.0) * ax + 0.5 * ay <= apothem)
end

function _in_hex_strict(x::Float64, y::Float64, r::Float64)
    ax = abs(x)
    ay = abs(y)
    apothem = 0.5 * sqrt(3.0) * r
    return ay < apothem && (0.5 * sqrt(3.0) * ax + 0.5 * ay < apothem)
end

function contains(s::HexagonalPrism, x::Real, y::Real, z::Real)
    abs(Float64(z)) <= s.height / 2 || return false
    return _in_hex_section(Float64(x), Float64(y), s.basal_radius)
end

volume(s::Sphere) = 4 / 3 * pi * s.radius^3
volume(s::Spheroid) = 4 / 3 * pi * s.a^2 * s.c
volume(s::Ellipsoid) = 4 / 3 * pi * s.a * s.b * s.c
volume(s::Cylinder) = pi * s.radius^2 * s.height
volume(s::HexagonalPrism) = 3 * sqrt(3) / 2 * s.basal_radius^2 * s.height

surface_area(s::Sphere) = 4pi * s.radius^2

function surface_area(s::Spheroid)
    a, c = s.a, s.c
    isapprox(a, c; rtol=1e-12, atol=0.0) && return 4pi * a^2
    if c > a
        e = sqrt(1 - a^2 / c^2)
        return 2pi * a^2 * (1 + c * asin(e) / (a * e))
    else
        e = sqrt(1 - c^2 / a^2)
        return 2pi * a^2 * (1 + (1 - e^2) * atanh(e) / e)
    end
end

function surface_area(s::Ellipsoid)
    p = 1.6075
    a, b, c = s.a, s.b, s.c
    return 4pi * ((a^p * b^p + a^p * c^p + b^p * c^p) / 3)^(1 / p)
end

surface_area(s::Cylinder) = 2pi * s.radius * (s.radius + s.height)
surface_area(s::HexagonalPrism) = 3 * sqrt(3) * s.basal_radius^2 + 6 * s.basal_radius * s.height

bounding_box(s::Sphere) =
    ((-s.radius, -s.radius, -s.radius), (s.radius, s.radius, s.radius))

bounding_box(s::Spheroid) =
    ((-s.a, -s.a, -s.c), (s.a, s.a, s.c))

bounding_box(s::Ellipsoid) =
    ((-s.a, -s.b, -s.c), (s.a, s.b, s.c))

bounding_box(s::Cylinder) =
    ((-s.radius, -s.radius, -s.height / 2), (s.radius, s.radius, s.height / 2))

function bounding_box(s::HexagonalPrism)
    R = s.basal_radius
    return ((-R, -sqrt(3) * R / 2, -s.height / 2),
        (R, sqrt(3) * R / 2, s.height / 2))
end

aspect_ratio(s::Spheroid) = s.c / s.a
aspect_ratio(s::Cylinder) = s.height / (2 * s.radius)

surface_points(s::Sphere; ntheta=32, nphi=64) =
    _ellipsoid_surface_points(s.radius, s.radius, s.radius; ntheta=ntheta, nphi=nphi)

surface_points(s::Spheroid; ntheta=32, nphi=64) =
    _ellipsoid_surface_points(s.a, s.a, s.c; ntheta=ntheta, nphi=nphi)

surface_points(s::Ellipsoid; ntheta=32, nphi=64) =
    _ellipsoid_surface_points(s.a, s.b, s.c; ntheta=ntheta, nphi=nphi)

normal_vectors(s::Sphere; ntheta=32, nphi=64) =
    _radial_normals(surface_points(s; ntheta=ntheta, nphi=nphi))

normal_vectors(s::Spheroid; ntheta=32, nphi=64) =
    _ellipsoid_normals(surface_points(s; ntheta=ntheta, nphi=nphi), s.a, s.a, s.c)

normal_vectors(s::Ellipsoid; ntheta=32, nphi=64) =
    _ellipsoid_normals(surface_points(s; ntheta=ntheta, nphi=nphi), s.a, s.b, s.c)

to_mesh(s::Sphere; resolution=:medium) =
    _mesh_from_latlon(s.radius, s.radius, s.radius; resolution=resolution)

to_mesh(s::Spheroid; resolution=:medium) =
    _mesh_from_latlon(s.a, s.a, s.c; resolution=resolution)

to_mesh(s::Ellipsoid; resolution=:medium) =
    _mesh_from_latlon(s.a, s.b, s.c; resolution=resolution)

function to_mesh(s::Cylinder; resolution=:medium)
    _, nphi = _resolution_counts(resolution)
    vertices = Point3[]
    faces = NTuple{3,Int}[]
    h = s.height / 2
    for z in (-h, h), j in 0:(nphi - 1)
        phi = 2pi * j / nphi
        push!(vertices, (s.radius * cos(phi), s.radius * sin(phi), z))
    end
    bottom_center = length(vertices) + 1
    push!(vertices, (0.0, 0.0, -h))
    top_center = length(vertices) + 1
    push!(vertices, (0.0, 0.0, h))
    bottom(j) = mod(j, nphi) + 1
    top(j) = nphi + mod(j, nphi) + 1
    for j in 0:(nphi - 1)
        push!(faces, (bottom(j), bottom(j + 1), top(j + 1)))
        push!(faces, (bottom(j), top(j + 1), top(j)))
        push!(faces, (bottom_center, bottom(j + 1), bottom(j)))
        push!(faces, (top_center, top(j), top(j + 1)))
    end
    return SurfaceMesh(vertices, faces)
end

function surface_points(s::Cylinder; ntheta=32, nphi=64)
    return to_mesh(s; resolution=(ntheta, nphi)).vertices
end

function normal_vectors(s::Cylinder; ntheta=32, nphi=64)
    return [_normalize3((p[1], p[2], isapprox(abs(p[3]), s.height / 2) &&
        p[1]^2 + p[2]^2 < eps(Float64) ? sign(p[3]) : 0.0)) for
        p in surface_points(s; ntheta=ntheta, nphi=nphi)]
end

function _hex_vertices(s::HexagonalPrism)
    R = s.basal_radius
    h = s.height / 2
    bottom = Point3[(R * cos(k * pi / 3), R * sin(k * pi / 3), -h) for k in 0:5]
    top = Point3[(x, y, h) for (x, y, _) in bottom]
    return vcat(bottom, top)
end

function to_mesh(s::HexagonalPrism; resolution=:medium)
    vertices = _hex_vertices(s)
    raw_faces = NTuple{3,Int}[]
    for j in 1:6
        j2 = mod(j, 6) + 1
        push!(raw_faces, (j, j2, j2 + 6))
        push!(raw_faces, (j, j2 + 6, j + 6))
        2 <= j <= 5 && push!(raw_faces, (1, j, j2))
        2 <= j <= 5 && push!(raw_faces, (7, j2 + 6, j + 6))
    end
    faces = NTuple{3,Int}[]
    for f in raw_faces
        p = _orient_outward(vertices[f[1]], vertices[f[2]], vertices[f[3]])
        ids = Int[findfirst(==(q), vertices) for q in p]
        push!(faces, (ids[1], ids[2], ids[3]))
    end
    return SurfaceMesh(vertices, faces)
end

surface_points(s::HexagonalPrism; ntheta=32, nphi=64) = to_mesh(s).vertices
normal_vectors(s::HexagonalPrism; ntheta=32, nphi=64) =
    _radial_normals(surface_points(s; ntheta=ntheta, nphi=nphi))
