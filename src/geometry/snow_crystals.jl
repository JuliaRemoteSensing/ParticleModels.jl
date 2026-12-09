_hex_contains_xy(x, y, radius) = begin
    qx = abs(Float64(x))
    qy = abs(Float64(y))
    R = Float64(radius)
    qx <= R && sqrt(3) * qy + qx <= sqrt(3) * R
end

function _direction_basis(direction)
    w = _normalize3(direction)
    helper = abs(_dot3(w, (0.0, 0.0, 1.0))) > 0.92 ?
        (1.0, 0.0, 0.0) : (0.0, 0.0, 1.0)
    u = _normalize3(_cross3(helper, w))
    v = _normalize3(_cross3(w, u))
    return u, v, w
end

function _basis_matrix(direction)
    u, v, w = _direction_basis(direction)
    return [
        u[1] v[1] w[1]
        u[2] v[2] w[2]
        u[3] v[3] w[3]
    ]
end

_from_basis(p_local, basis) =
    _add3(_add3(_mul3(p_local[1], basis[1]), _mul3(p_local[2], basis[2])),
        _mul3(p_local[3], basis[3]))

function _fibonacci_directions(count::Integer, seed::Integer)
    n = Int(count)
    n >= 1 || throw(ArgumentError("direction count must be positive"))
    golden = pi * (3 - sqrt(5))
    dirs = Point3[]
    sizehint!(dirs, n)
    for i in 1:n
        z = 1 - 2 * (i - 0.5) / n
        phi = golden * (i - 1) + 2pi * _hash01_grs(seed, i, 71, 1)
        rxy = sqrt(max(0.0, 1 - z * z))
        push!(dirs, (rxy * cos(phi), rxy * sin(phi), z))
    end
    return dirs
end

function _mesh_contains(mesh::SurfaceMesh, x::Real, y::Real, z::Real)
    origin = (Float64(x), Float64(y), Float64(z))
    direction = _normalize3((1.0, 0.3713906763541037, 0.21728689675164017))
    hits = 0
    for face in mesh.faces
        _ray_triangle_intersection(origin, direction,
            mesh.vertices[face[1]], mesh.vertices[face[2]], mesh.vertices[face[3]]) &&
            (hits += 1)
    end
    return isodd(hits)
end

"""
    SquarePyramid(base_width, height)

Closed square-pyramid particle centered on the origin. The square base is at
`z=-height/2` and the apex is at `z=height/2`.
"""
struct SquarePyramid <: AbstractParticleShape
    base_width::Float64
    height::Float64
    function SquarePyramid(base_width::Real, height::Real)
        return new(_require_positive("base_width", base_width),
            _require_positive("height", height))
    end
end

function contains(shape::SquarePyramid, x::Real, y::Real, z::Real)
    h = shape.height
    zz = Float64(z)
    -h / 2 <= zz <= h / 2 || return false
    half_width = shape.base_width / 2 * (h / 2 - zz) / h
    return abs(x) <= half_width && abs(y) <= half_width
end

volume(shape::SquarePyramid) = shape.base_width^2 * shape.height / 3
surface_area(shape::SquarePyramid) =
    shape.base_width^2 + 2 * shape.base_width *
    sqrt((shape.base_width / 2)^2 + shape.height^2)
bounding_box(shape::SquarePyramid) =
    ((-shape.base_width / 2, -shape.base_width / 2, -shape.height / 2),
        (shape.base_width / 2, shape.base_width / 2, shape.height / 2))

function to_mesh(shape::SquarePyramid; resolution=:medium)
    w = shape.base_width / 2
    h = shape.height / 2
    vertices = Point3[(-w, -w, -h), (w, -w, -h), (w, w, -h), (-w, w, -h),
        (0.0, 0.0, h)]
    raw = [(1, 3, 2), (1, 4, 3), (1, 2, 5), (2, 3, 5), (3, 4, 5), (4, 1, 5)]
    faces = NTuple{3,Int}[]
    for f in raw
        p = _orient_outward(vertices[f[1]], vertices[f[2]], vertices[f[3]])
        ids = Int[findfirst(==(q), vertices) for q in p]
        push!(faces, (ids[1], ids[2], ids[3]))
    end
    return SurfaceMesh(vertices, faces)
end

surface_points(shape::SquarePyramid; ntheta=32, nphi=64) = to_mesh(shape).vertices
normal_vectors(shape::SquarePyramid; ntheta=32, nphi=64) =
    [_triangle_normal(to_mesh(shape).vertices[f[1]], to_mesh(shape).vertices[f[2]],
        to_mesh(shape).vertices[f[3]]) for f in to_mesh(shape).faces]

"""
    PyramidStackParticle(; pyramid_count=12, base_width=0.35, height=0.55)

Random reproducible aggregate of square pyramids. This captures the
four-sided-pyramid stacking morphology often used as an engineering irregular
ice-particle model. Overlaps are allowed; reported volume is the sum of
component volumes.
"""
struct PyramidStackParticle <: AbstractParticleShape
    pyramids::Vector{AbstractParticleShape}
    seed::Int
end

function PyramidStackParticle(; pyramid_count::Integer=12, base_width::Real=0.35,
        height::Real=0.55, cluster_radius::Real=0.7, seed::Integer=1)
    count = Int(pyramid_count)
    count >= 1 || throw(ArgumentError("pyramid_count must be positive"))
    width = _require_positive("base_width", base_width)
    h = _require_positive("height", height)
    cluster = _require_positive("cluster_radius", cluster_radius)
    directions = _fibonacci_directions(count, seed)
    parts = AbstractParticleShape[]
    for i in 1:count
        scale = 0.75 + 0.45 * _hash01_grs(seed, i, 80, 1)
        base = SquarePyramid(width * scale, h * scale)
        R = _basis_matrix(directions[i])
        distance = i == 1 ? 0.0 : cluster * _hash01_grs(seed, i, 81, 1)^(1 / 3)
        push!(parts, translate(rotate(base, R), _mul3(distance, directions[i])))
    end
    return PyramidStackParticle(parts, Int(seed))
end

contains(shape::PyramidStackParticle, x::Real, y::Real, z::Real) =
    any(p -> contains(p, x, y, z), shape.pyramids)
volume(shape::PyramidStackParticle) = sum(volume(p) for p in shape.pyramids)
surface_area(shape::PyramidStackParticle) = sum(surface_area(p) for p in shape.pyramids)
bounding_box(shape::PyramidStackParticle) = begin
    boxes = [bounding_box(p) for p in shape.pyramids]
    lows = first.(boxes)
    highs = last.(boxes)
    ((minimum(p[1] for p in lows), minimum(p[2] for p in lows), minimum(p[3] for p in lows)),
        (maximum(p[1] for p in highs), maximum(p[2] for p in highs), maximum(p[3] for p in highs)))
end
to_mesh(shape::PyramidStackParticle; resolution=:medium) =
    _merge_meshes(to_mesh(p; resolution=resolution) for p in shape.pyramids)
surface_points(shape::PyramidStackParticle; ntheta=32, nphi=64) =
    to_mesh(shape; resolution=(ntheta, nphi)).vertices
normal_vectors(shape::PyramidStackParticle; ntheta=32, nphi=64) =
    [_normalize3(p) for p in surface_points(shape; ntheta=ntheta, nphi=nphi)]

function _hex_ring(radius, z)
    return Point3[(radius * cos(k * pi / 3), radius * sin(k * pi / 3), z) for k in 0:5]
end

function _bullet_mesh(radius, length, tip_fraction)
    tip_h = length * tip_fraction
    body_h = length - tip_h
    base = _hex_ring(radius, 0.0)
    shoulder = _hex_ring(radius, body_h)
    vertices = vcat(base, shoulder, Point3[(0.0, 0.0, length), (0.0, 0.0, 0.0)])
    apex = 13
    base_center = 14
    faces = NTuple{3,Int}[]
    for j in 1:6
        j2 = mod(j, 6) + 1
        push!(faces, (j, j2, j2 + 6))
        push!(faces, (j, j2 + 6, j + 6))
        push!(faces, (j + 6, j2 + 6, apex))
        push!(faces, (base_center, j2, j))
    end
    return SurfaceMesh(vertices, faces)
end

"""
    BulletRosette(; arm_count=6, length=1, radius=0.12)

Polycrystal bullet-rosette particle built from hexagonal bullet arms radiating
from the origin. Each arm is a hexagonal prism with a pyramidal distal cap.
"""
struct BulletRosette <: AbstractParticleShape
    arm_count::Int
    length::Float64
    radius::Float64
    tip_fraction::Float64
    directions::Vector{Point3}
end

function BulletRosette(; arm_count::Integer=6, length::Real=1.0, radius::Real=0.12,
        tip_fraction::Real=0.25, seed::Integer=1, directions=nothing)
    len = _require_positive("length", length)
    rad = _require_positive("radius", radius)
    tip = Float64(tip_fraction)
    0 < tip < 1 || throw(ArgumentError("tip_fraction must be between zero and one"))
    dirs = isnothing(directions) ?
        _fibonacci_directions(arm_count, seed) :
        [_normalize3(_point3(d)) for d in directions]
    isempty(dirs) && throw(ArgumentError("directions cannot be empty"))
    return BulletRosette(Base.length(dirs), len, rad, tip, dirs)
end

function contains(shape::BulletRosette, x::Real, y::Real, z::Real)
    p = (Float64(x), Float64(y), Float64(z))
    body_h = shape.length * (1 - shape.tip_fraction)
    tip_h = shape.length - body_h
    for direction in shape.directions
        basis = _direction_basis(direction)
        lx, ly, lz = (_dot3(p, basis[1]), _dot3(p, basis[2]), _dot3(p, basis[3]))
        0 <= lz <= shape.length || continue
        local_radius = lz <= body_h ? shape.radius :
            shape.radius * (1 - (lz - body_h) / tip_h)
        _hex_contains_xy(lx, ly, local_radius) && return true
    end
    return false
end

function to_mesh(shape::BulletRosette; resolution=:medium)
    local_mesh = _bullet_mesh(shape.radius, shape.length, shape.tip_fraction)
    meshes = SurfaceMesh[]
    for direction in shape.directions
        basis = _direction_basis(direction)
        push!(meshes, SurfaceMesh([_from_basis(v, basis) for v in local_mesh.vertices],
            local_mesh.faces))
    end
    return _merge_meshes(meshes)
end

volume(shape::BulletRosette) = begin
    base_area = 3sqrt(3) / 2 * shape.radius^2
    body_h = shape.length * (1 - shape.tip_fraction)
    tip_h = shape.length - body_h
    shape.arm_count * base_area * (body_h + tip_h / 3)
end
surface_area(shape::BulletRosette) = _mesh_surface_area(to_mesh(shape; resolution=:low))
bounding_box(shape::BulletRosette) = _bbox_from_points(to_mesh(shape; resolution=:low).vertices)
surface_points(shape::BulletRosette; ntheta=32, nphi=64) =
    to_mesh(shape; resolution=(ntheta, nphi)).vertices
normal_vectors(shape::BulletRosette; ntheta=32, nphi=64) =
    [_normalize3(p) for p in surface_points(shape; ntheta=ntheta, nphi=nphi)]

_signed_sixfold_delta(phi) = begin
    period = pi / 3
    mod(Float64(phi) + period / 2, period) - period / 2
end

function _radial_plate_area(radius_function; nphi=720)
    dphi = 2pi / nphi
    total = 0.0
    for i in 1:nphi
        phi = (i - 0.5) * dphi
        total += radius_function(phi)^2
    end
    return 0.5 * total * dphi
end

function _extruded_radial_mesh(radius_function, thickness; nphi=192)
    half = thickness / 2
    bottom = Point3[]
    top = Point3[]
    for j in 0:(nphi - 1)
        phi = 2pi * j / nphi
        r = radius_function(phi)
        x, y = r * cos(phi), r * sin(phi)
        push!(bottom, (x, y, -half))
        push!(top, (x, y, half))
    end
    vertices = vcat(bottom, top, Point3[(0.0, 0.0, -half), (0.0, 0.0, half)])
    bottom_center = 2nphi + 1
    top_center = 2nphi + 2
    bottom_idx(j) = mod(j, nphi) + 1
    top_idx(j) = nphi + mod(j, nphi) + 1
    faces = NTuple{3,Int}[]
    for j in 0:(nphi - 1)
        j2 = j + 1
        push!(faces, (bottom_idx(j), bottom_idx(j2), top_idx(j2)))
        push!(faces, (bottom_idx(j), top_idx(j2), top_idx(j)))
        push!(faces, (top_center, top_idx(j), top_idx(j2)))
        push!(faces, (bottom_center, bottom_idx(j2), bottom_idx(j)))
    end
    return SurfaceMesh(vertices, faces)
end

"""
    SectorSnowflake(outer_radius; inner_radius=0.22, thickness=0.06)

Six-fold sector-plate snow crystal represented as an extruded star-shaped
radial plate.
"""
struct SectorSnowflake <: AbstractParticleShape
    outer_radius::Float64
    inner_radius::Float64
    thickness::Float64
    sector_angle::Float64
end

function SectorSnowflake(outer_radius::Real=1.0; inner_radius::Real=0.22,
        thickness::Real=0.06, sector_angle::Real=pi / 4)
    outer = _require_positive("outer_radius", outer_radius)
    inner = _require_positive("inner_radius", inner_radius)
    inner < outer || throw(ArgumentError("inner_radius must be smaller than outer_radius"))
    thick = _require_positive("thickness", thickness)
    angle = Float64(sector_angle)
    0 < angle < pi / 3 || throw(ArgumentError("sector_angle must be between 0 and pi/3"))
    return SectorSnowflake(outer, inner, thick, angle)
end

function radius_at(shape::SectorSnowflake, theta::Real, phi::Real)
    delta = abs(_signed_sixfold_delta(phi))
    return delta <= shape.sector_angle / 2 ? shape.outer_radius : shape.inner_radius
end

_plate_radius(shape::SectorSnowflake, phi) = radius_at(shape, pi / 2, phi)

function contains(shape::SectorSnowflake, x::Real, y::Real, z::Real)
    abs(z) <= shape.thickness / 2 || return false
    rho = sqrt(x * x + y * y)
    phi = atan(y, x)
    return rho <= _plate_radius(shape, phi)
end

volume(shape::SectorSnowflake) =
    _radial_plate_area(phi -> _plate_radius(shape, phi)) * shape.thickness
surface_area(shape::SectorSnowflake) = _mesh_surface_area(to_mesh(shape; resolution=:medium))
bounding_box(shape::SectorSnowflake) =
    ((-shape.outer_radius, -shape.outer_radius, -shape.thickness / 2),
        (shape.outer_radius, shape.outer_radius, shape.thickness / 2))
to_mesh(shape::SectorSnowflake; resolution=:medium) = begin
    _, nphi = _resolution_counts(resolution)
    _extruded_radial_mesh(phi -> _plate_radius(shape, phi), shape.thickness; nphi=3nphi)
end
surface_points(shape::SectorSnowflake; ntheta=32, nphi=64) =
    to_mesh(shape; resolution=(ntheta, nphi)).vertices
normal_vectors(shape::SectorSnowflake; ntheta=32, nphi=64) =
    [_normalize3(p) for p in surface_points(shape; ntheta=ntheta, nphi=nphi)]

"""
    DendriteSnowflake(outer_radius; thickness=0.045)

Six-fold dendritic plate with narrow main arms and side branches represented by
a smooth radial outline and finite thickness.
"""
struct DendriteSnowflake <: AbstractParticleShape
    outer_radius::Float64
    core_radius::Float64
    thickness::Float64
    main_width::Float64
    branch_angle::Float64
    branch_width::Float64
    branch_strength::Float64
end

function DendriteSnowflake(outer_radius::Real=1.0; core_radius::Real=0.18,
        thickness::Real=0.045, main_width::Real=0.11, branch_angle::Real=pi / 9,
        branch_width::Real=0.075, branch_strength::Real=0.72)
    outer = _require_positive("outer_radius", outer_radius)
    core = _require_positive("core_radius", core_radius)
    core < outer || throw(ArgumentError("core_radius must be smaller than outer_radius"))
    thick = _require_positive("thickness", thickness)
    main = _require_positive("main_width", main_width)
    bangle = Float64(branch_angle)
    0 < bangle < pi / 3 || throw(ArgumentError("branch_angle must be between 0 and pi/3"))
    bwidth = _require_positive("branch_width", branch_width)
    strength = Float64(branch_strength)
    0 <= strength <= 1 || throw(ArgumentError("branch_strength must be between zero and one"))
    return DendriteSnowflake(outer, core, thick, main, bangle, bwidth, strength)
end

function _plate_radius(shape::DendriteSnowflake, phi)
    delta = _signed_sixfold_delta(phi)
    main = exp(-(delta / shape.main_width)^2)
    branch = max(exp(-((delta - shape.branch_angle) / shape.branch_width)^2),
        exp(-((delta + shape.branch_angle) / shape.branch_width)^2))
    ridge = max(main, shape.branch_strength * branch)
    return shape.core_radius + (shape.outer_radius - shape.core_radius) * ridge
end

radius_at(shape::DendriteSnowflake, theta::Real, phi::Real) =
    _plate_radius(shape, phi)

function contains(shape::DendriteSnowflake, x::Real, y::Real, z::Real)
    abs(z) <= shape.thickness / 2 || return false
    rho = sqrt(x * x + y * y)
    return rho <= _plate_radius(shape, atan(y, x))
end

volume(shape::DendriteSnowflake) =
    _radial_plate_area(phi -> _plate_radius(shape, phi)) * shape.thickness
surface_area(shape::DendriteSnowflake) = _mesh_surface_area(to_mesh(shape; resolution=:medium))
bounding_box(shape::DendriteSnowflake) =
    ((-shape.outer_radius, -shape.outer_radius, -shape.thickness / 2),
        (shape.outer_radius, shape.outer_radius, shape.thickness / 2))
to_mesh(shape::DendriteSnowflake; resolution=:medium) = begin
    _, nphi = _resolution_counts(resolution)
    _extruded_radial_mesh(phi -> _plate_radius(shape, phi), shape.thickness; nphi=3nphi)
end
surface_points(shape::DendriteSnowflake; ntheta=32, nphi=64) =
    to_mesh(shape; resolution=(ntheta, nphi)).vertices
normal_vectors(shape::DendriteSnowflake; ntheta=32, nphi=64) =
    [_normalize3(p) for p in surface_points(shape; ntheta=ntheta, nphi=nphi)]

_norm2(p) = _dot3(p, p)

function _plane_solution(p1, p2, p3)
    n1, n2, n3 = p1.normal, p2.normal, p3.normal
    det = _dot3(n1, _cross3(n2, n3))
    abs(det) < 1e-11 && return nothing
    term = _add3(_add3(_mul3(p1.rhs, _cross3(n2, n3)),
        _mul3(p2.rhs, _cross3(n3, n1))), _mul3(p3.rhs, _cross3(n1, n2)))
    return _mul3(inv(det), term)
end

function _deduplicate_points(points; tolerance=1e-8)
    dict = Dict{NTuple{3,Int},Int}()
    unique = Point3[]
    for p in points
        key = (round(Int, p[1] / tolerance), round(Int, p[2] / tolerance),
            round(Int, p[3] / tolerance))
        if !haskey(dict, key)
            dict[key] = length(unique) + 1
            push!(unique, p)
        end
    end
    return unique
end

function _sort_on_plane(points, normal)
    n = _normalize3(normal)
    helper = abs(_dot3(n, (0.0, 0.0, 1.0))) > 0.92 ?
        (1.0, 0.0, 0.0) : (0.0, 0.0, 1.0)
    u = _normalize3(_cross3(helper, n))
    v = _normalize3(_cross3(n, u))
    c = (sum(p[1] for p in points) / length(points),
        sum(p[2] for p in points) / length(points),
        sum(p[3] for p in points) / length(points))
    return sort(points, by=p -> atan(_dot3(_sub3(p, c), v), _dot3(_sub3(p, c), u)))
end

function _voronoi_planes(points, internal_count, cell_index, clip_radius)
    si = points[cell_index]
    planes = NamedTuple[]
    for (j, sj) in enumerate(points)
        j == cell_index && continue
        normal = _mul3(2.0, _sub3(sj, si))
        rhs = _norm2(sj) - _norm2(si)
        push!(planes, (normal=normal, rhs=rhs, visible=j > internal_count))
    end
    for axis in 1:3, sign in (-1.0, 1.0)
        normal = axis == 1 ? (sign, 0.0, 0.0) :
            axis == 2 ? (0.0, sign, 0.0) : (0.0, 0.0, sign)
        push!(planes, (normal=normal, rhs=clip_radius, visible=true))
    end
    return planes
end

function _cell_vertices(planes, clip_radius)
    candidates = Point3[]
    tol = max(1e-8, 1e-8 * clip_radius)
    for a in 1:(length(planes) - 2), b in (a + 1):(length(planes) - 1),
            c in (b + 1):length(planes)
        p = _plane_solution(planes[a], planes[b], planes[c])
        isnothing(p) && continue
        all(_dot3(pl.normal, p) <= pl.rhs + 64tol for pl in planes) &&
            push!(candidates, p)
    end
    return _deduplicate_points(candidates; tolerance=tol)
end

function _convex_cell_mesh(points, internal_count, cell_index, clip_radius; visible_only)
    planes = _voronoi_planes(points, internal_count, cell_index, clip_radius)
    vertices = _cell_vertices(planes, clip_radius)
    faces = NTuple{3,Int}[]
    length(vertices) >= 4 || return SurfaceMesh(vertices, faces)
    tol = max(1e-7, 1e-7 * clip_radius)
    index = Dict{Point3,Int}(p => i for (i, p) in enumerate(vertices))
    for plane in planes
        visible_only && !plane.visible && continue
        face_points = [p for p in vertices if abs(_dot3(plane.normal, p) - plane.rhs) <= tol]
        length(face_points) >= 3 || continue
        ordered = _sort_on_plane(face_points, plane.normal)
        ids = [index[p] for p in ordered]
        for k in 2:(length(ids) - 1)
            push!(faces, (ids[1], ids[k], ids[k + 1]))
        end
    end
    return SurfaceMesh(vertices, faces)
end

"""
    VoronoiIrregularAggregate(; cell_count=8, cluster_radius=1)

Irregular aggregate formed from bounded Voronoi cells. Internal generator
points define solid cells; external shell points carve an irregular outer
surface. The resulting particle is a closed polyhedral aggregate suitable for
mesh export and T-matrix preprocessing experiments.
"""
struct VoronoiIrregularAggregate <: AbstractParticleShape
    seed_points::Vector{Point3}
    boundary_points::Vector{Point3}
    clip_radius::Float64
    seed::Int
end

function VoronoiIrregularAggregate(; cell_count::Integer=8, cluster_radius::Real=1.0,
        boundary_seed_count::Integer=32, seed::Integer=1, clip_radius=nothing)
    count = Int(cell_count)
    count >= 1 || throw(ArgumentError("cell_count must be positive"))
    boundary_count = Int(boundary_seed_count)
    boundary_count >= 8 || throw(ArgumentError("boundary_seed_count must be at least 8"))
    cluster = _require_positive("cluster_radius", cluster_radius)
    clip = isnothing(clip_radius) ? 1.25 * cluster : _require_positive("clip_radius", clip_radius)
    internal = Point3[]
    for i in 1:count
        direction = i == 1 ? (0.0, 0.0, 0.0) : _aggregate_direction(seed, i)
        distance = i == 1 ? 0.0 : 0.72 * cluster * _hash01_grs(seed, i, 91, 1)^(1 / 3)
        push!(internal, _mul3(distance, direction))
    end
    external_dirs = _fibonacci_directions(boundary_count, seed + 7919)
    external = [_mul3(1.35 * clip, d) for d in external_dirs]
    return VoronoiIrregularAggregate(internal, external, clip, Int(seed))
end

_voronoi_points(shape::VoronoiIrregularAggregate) =
    vcat(shape.seed_points, shape.boundary_points)

function contains(shape::VoronoiIrregularAggregate, x::Real, y::Real, z::Real)
    p = (Float64(x), Float64(y), Float64(z))
    points = _voronoi_points(shape)
    internal_count = length(shape.seed_points)
    for i in 1:internal_count
        planes = _voronoi_planes(points, internal_count, i, shape.clip_radius)
        all(_dot3(pl.normal, p) <= pl.rhs + 1e-9 for pl in planes) && return true
    end
    return false
end

function to_mesh(shape::VoronoiIrregularAggregate; resolution=:medium)
    points = _voronoi_points(shape)
    internal_count = length(shape.seed_points)
    meshes = SurfaceMesh[]
    for i in 1:internal_count
        push!(meshes, _convex_cell_mesh(points, internal_count, i, shape.clip_radius;
            visible_only=true))
    end
    return _merge_meshes(meshes)
end

function volume(shape::VoronoiIrregularAggregate)
    points = _voronoi_points(shape)
    internal_count = length(shape.seed_points)
    total = 0.0
    for i in 1:internal_count
        mesh = _convex_cell_mesh(points, internal_count, i, shape.clip_radius;
            visible_only=false)
        total += _mesh_volume(mesh)
    end
    return total
end

surface_area(shape::VoronoiIrregularAggregate) =
    _mesh_surface_area(to_mesh(shape; resolution=:low))
bounding_box(shape::VoronoiIrregularAggregate) =
    _bbox_from_points(to_mesh(shape; resolution=:low).vertices)
surface_points(shape::VoronoiIrregularAggregate; ntheta=32, nphi=64) =
    to_mesh(shape; resolution=:low).vertices
normal_vectors(shape::VoronoiIrregularAggregate; ntheta=32, nphi=64) =
    [_normalize3(p) for p in surface_points(shape; ntheta=ntheta, nphi=nphi)]
