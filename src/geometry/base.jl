const Point3 = NTuple{3,Float64}

"""
    SurfaceMesh(vertices, faces)

Triangle surface mesh using 1-based vertex indices.
"""
struct SurfaceMesh
    vertices::Vector{Point3}
    faces::Vector{NTuple{3,Int}}
end

_point3(p) = (Float64(p[1]), Float64(p[2]), Float64(p[3]))

function _require_positive(name, value)
    v = Float64(value)
    (isfinite(v) && v > 0) || throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _norm3(v)
    x, y, z = v
    return sqrt(x * x + y * y + z * z)
end

function _normalize3(v)
    n = _norm3(v)
    n > 0 || return (0.0, 0.0, 1.0)
    x, y, z = v
    return (x / n, y / n, z / n)
end

_add3(a, b) = (a[1] + b[1], a[2] + b[2], a[3] + b[3])
_sub3(a, b) = (a[1] - b[1], a[2] - b[2], a[3] - b[3])
_mul3(s, a) = (s * a[1], s * a[2], s * a[3])

function _matmul3(R, p)
    return (
        R[1, 1] * p[1] + R[1, 2] * p[2] + R[1, 3] * p[3],
        R[2, 1] * p[1] + R[2, 2] * p[2] + R[2, 3] * p[3],
        R[3, 1] * p[1] + R[3, 2] * p[2] + R[3, 3] * p[3],
    )
end

function _matTmul3(R, p)
    return (
        R[1, 1] * p[1] + R[2, 1] * p[2] + R[3, 1] * p[3],
        R[1, 2] * p[1] + R[2, 2] * p[2] + R[3, 2] * p[3],
        R[1, 3] * p[1] + R[2, 3] * p[2] + R[3, 3] * p[3],
    )
end

"""
    volume(shape)

Return the particle volume in cubic SI units if shape dimensions are SI.
"""
volume(shape::AbstractParticleShape) =
    throw(MethodError(volume, (shape,)))

"""
    surface_area(shape)

Return the surface area in square SI units if shape dimensions are SI.
"""
surface_area(shape::AbstractParticleShape) =
    throw(MethodError(surface_area, (shape,)))

"""
    bounding_box(shape)

Return `((xmin, ymin, zmin), (xmax, ymax, zmax))`.
"""
bounding_box(shape::AbstractParticleShape) =
    throw(MethodError(bounding_box, (shape,)))

"""
    equivalent_radius(shape)

Radius of a volume-equivalent sphere.
"""
equivalent_radius(shape::AbstractParticleShape) =
    (3 * volume(shape) / (4pi))^(1 / 3)

"""
    aspect_ratio(shape)

Ratio between the largest and smallest bounding-box extents.
"""
function aspect_ratio(shape::AbstractParticleShape)
    lo, hi = bounding_box(shape)
    extents = (hi[1] - lo[1], hi[2] - lo[2], hi[3] - lo[3])
    return maximum(extents) / minimum(extents)
end

"""
    contains(shape::AbstractParticleShape, p)
    contains(shape::AbstractParticleShape, x, y, z) -> Bool

Return `true` if the Cartesian point `(x, y, z)` lies inside or on the boundary
of `shape`.
"""
contains(shape::AbstractParticleShape, p) = contains(shape, _point3(p)...)
contains(shape::AbstractParticleShape, x::Real, y::Real, z::Real) =
    throw(MethodError(contains, (shape, x, y, z)))

"""
    surface_points(shape; ntheta=32, nphi=64)

Sample points on the shape surface.
"""
function surface_points(shape::AbstractParticleShape; ntheta=32, nphi=64)
    return to_mesh(shape; resolution=(ntheta, nphi)).vertices
end

"""
    normal_vectors(shape; ntheta=32, nphi=64)

Sample outward normal vectors. The generic fallback returns radial normals.
"""
function normal_vectors(shape::AbstractParticleShape; ntheta=32, nphi=64)
    return [_normalize3(p) for p in surface_points(shape; ntheta=ntheta, nphi=nphi)]
end

"""
    to_mesh(shape::AbstractParticleShape; resolution=:medium) -> SurfaceMesh

Discretize the surface of `shape` into a triangular [`SurfaceMesh`](@ref).
"""
to_mesh(shape::AbstractParticleShape; resolution=:medium) =
    throw(MethodError(to_mesh, (shape,)))

"""
    ScaledShape(shape, factor)

Uniformly scaled wrapper around `shape` (created via [`rescale`](@ref)).
"""
struct ScaledShape{S<:AbstractParticleShape} <: AbstractParticleShape
    shape::S
    factor::Float64
end

"""
    TranslatedShape(shape, offset)

Rigidly translated wrapper around `shape` (created via [`translate`](@ref)).
"""
struct TranslatedShape{S<:AbstractParticleShape} <: AbstractParticleShape
    shape::S
    offset::Point3
end

"""
    RotatedShape(shape, R)

Rigidly rotated wrapper around `shape` with `3×3` orthogonal rotation matrix `R`
(created via [`rotate`](@ref)).
"""
struct RotatedShape{S<:AbstractParticleShape,T<:AbstractMatrix{<:Real}} <: AbstractParticleShape
    shape::S
    R::T
end

"""
    rescale(shape::AbstractParticleShape, factor::Real) -> ScaledShape

Return a uniformly rescaled copy of `shape` by positive `factor`.
"""
rescale(shape::AbstractParticleShape, factor::Real) =
    ScaledShape(shape, _require_positive("scale factor", factor))

"""
    translate(shape::AbstractParticleShape, offset) -> TranslatedShape
    translate(shape::AbstractParticleShape, dx, dy, dz) -> TranslatedShape

Return a copy of `shape` shifted by `(dx, dy, dz)`.
"""
translate(shape::AbstractParticleShape, offset) =
    TranslatedShape(shape, _point3(offset))

translate(shape::AbstractParticleShape, dx::Real, dy::Real, dz::Real) =
    translate(shape, (dx, dy, dz))

"""
    rotate(shape::AbstractParticleShape, R::AbstractMatrix{<:Real}) -> RotatedShape

Return a copy of `shape` rotated by the `3×3` rotation matrix `R`.
"""
function rotate(shape::AbstractParticleShape, R::AbstractMatrix{<:Real})
    size(R) == (3, 3) || throw(ArgumentError("rotation matrix must be 3x3"))
    return RotatedShape(shape, R)
end

contains(s::ScaledShape, x::Real, y::Real, z::Real) =
    contains(s.shape, x / s.factor, y / s.factor, z / s.factor)

function contains(s::TranslatedShape, x::Real, y::Real, z::Real)
    ox, oy, oz = s.offset
    return contains(s.shape, x - ox, y - oy, z - oz)
end

function contains(s::RotatedShape, x::Real, y::Real, z::Real)
    p = _matTmul3(s.R, (Float64(x), Float64(y), Float64(z)))
    return contains(s.shape, p...)
end

volume(s::ScaledShape) = s.factor^3 * volume(s.shape)
volume(s::TranslatedShape) = volume(s.shape)
volume(s::RotatedShape) = volume(s.shape)

surface_area(s::ScaledShape) = s.factor^2 * surface_area(s.shape)
surface_area(s::TranslatedShape) = surface_area(s.shape)
surface_area(s::RotatedShape) = surface_area(s.shape)

function bounding_box(s::ScaledShape)
    lo, hi = bounding_box(s.shape)
    return (_mul3(s.factor, lo), _mul3(s.factor, hi))
end

function _bbox_from_points(points)
    xs = (p[1] for p in points)
    ys = (p[2] for p in points)
    zs = (p[3] for p in points)
    return ((minimum(xs), minimum(ys), minimum(zs)), (maximum(xs), maximum(ys), maximum(zs)))
end

function _bbox_corners(lo, hi)
    return Point3[
        (x, y, z) for x in (lo[1], hi[1]) for y in (lo[2], hi[2]) for z in (lo[3], hi[3])
    ]
end

function bounding_box(s::TranslatedShape)
    lo, hi = bounding_box(s.shape)
    return (_add3(lo, s.offset), _add3(hi, s.offset))
end

function bounding_box(s::RotatedShape)
    lo, hi = bounding_box(s.shape)
    return _bbox_from_points(_matmul3(s.R, p) for p in _bbox_corners(lo, hi))
end

surface_points(s::ScaledShape; kwargs...) =
    [_mul3(s.factor, p) for p in surface_points(s.shape; kwargs...)]

surface_points(s::TranslatedShape; kwargs...) =
    [_add3(p, s.offset) for p in surface_points(s.shape; kwargs...)]

surface_points(s::RotatedShape; kwargs...) =
    [_matmul3(s.R, p) for p in surface_points(s.shape; kwargs...)]

normal_vectors(s::ScaledShape; kwargs...) = normal_vectors(s.shape; kwargs...)
normal_vectors(s::TranslatedShape; kwargs...) = normal_vectors(s.shape; kwargs...)
normal_vectors(s::RotatedShape; kwargs...) =
    [_normalize3(_matmul3(s.R, n)) for n in normal_vectors(s.shape; kwargs...)]

function to_mesh(s::ScaledShape; resolution=:medium)
    mesh = to_mesh(s.shape; resolution=resolution)
    return SurfaceMesh([_mul3(s.factor, p) for p in mesh.vertices], mesh.faces)
end

function to_mesh(s::TranslatedShape; resolution=:medium)
    mesh = to_mesh(s.shape; resolution=resolution)
    return SurfaceMesh([_add3(p, s.offset) for p in mesh.vertices], mesh.faces)
end

function to_mesh(s::RotatedShape; resolution=:medium)
    mesh = to_mesh(s.shape; resolution=resolution)
    return SurfaceMesh([_matmul3(s.R, p) for p in mesh.vertices], mesh.faces)
end
