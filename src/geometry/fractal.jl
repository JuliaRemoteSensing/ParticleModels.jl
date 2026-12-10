"""
    KochIrregularParticle(base_radius=1.0; generation=3, displacement_ratio=0.28,
        randomized=false, seed=1, normalize_volume=false)

Macke-like Koch irregular particle built from a regular tetrahedron. Each
surface triangle is recursively subdivided and the central sub-triangle is
raised along the outward normal, producing a closed rough triangular mesh.
This is an engineering Koch-like morphology, not an exact reproduction of any
single published ice-crystal construction.
"""
struct KochIrregularParticle <: AbstractParticleShape
    base_radius::Float64
    generation::Int
    displacement_ratio::Float64
    randomized::Bool
    seed::Int
    normalize_volume::Bool
    function KochIrregularParticle(base_radius::Real=1.0; generation::Integer=3,
            displacement_ratio::Real=0.28, randomized::Bool=false, seed::Integer=1,
            normalize_volume::Bool=false)
        radius = _require_positive("base_radius", base_radius)
        0 <= generation <= 5 || throw(ArgumentError("generation must be between 0 and 5"))
        ratio = Float64(displacement_ratio)
        ratio >= 0 || throw(ArgumentError("displacement_ratio must be non-negative"))
        return new(radius, Int(generation), ratio, randomized, Int(seed), normalize_volume)
    end
end

function _cross3(a, b)
    return (
        a[2] * b[3] - a[3] * b[2],
        a[3] * b[1] - a[1] * b[3],
        a[1] * b[2] - a[2] * b[1],
    )
end

_dot3(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
_mid3(a, b) = ((a[1] + b[1]) / 2, (a[2] + b[2]) / 2, (a[3] + b[3]) / 2)
_centroid3(a, b, c) = ((a[1] + b[1] + c[1]) / 3,
    (a[2] + b[2] + c[2]) / 3,
    (a[3] + b[3] + c[3]) / 3)

function _triangle_normal(p1, p2, p3)
    return _normalize3(_cross3(_sub3(p2, p1), _sub3(p3, p1)))
end

function _orient_outward(p1, p2, p3)
    c = _centroid3(p1, p2, p3)
    n = _triangle_normal(p1, p2, p3)
    return _dot3(n, c) >= 0 ? (p1, p2, p3) : (p1, p3, p2)
end

function _hash01(seed, generation, face_index, local_index)
    x = sin(12.9898 * seed + 78.233 * generation + 37.719 * face_index +
            19.913 * local_index) * 43758.5453123
    return x - floor(x)
end

function _koch_initial_mesh(radius)
    a = radius / sqrt(3)
    vertices = Point3[
        (a, a, a),
        (a, -a, -a),
        (-a, a, -a),
        (-a, -a, a),
    ]
    raw_faces = [(1, 3, 2), (1, 2, 4), (1, 4, 3), (2, 3, 4)]
    faces = NTuple{3,Int}[]
    for face in raw_faces
        p = _orient_outward(vertices[face[1]], vertices[face[2]], vertices[face[3]])
        ids = Int[]
        for q in p
            push!(ids, findfirst(==(q), vertices))
        end
        push!(faces, (ids[1], ids[2], ids[3]))
    end
    return SurfaceMesh(vertices, faces)
end

function _koch_expand_triangle(p1, p2, p3, displacement_ratio, randomized, seed,
        generation, face_index)
    p1, p2, p3 = _orient_outward(p1, p2, p3)
    m12 = _mid3(p1, p2)
    m23 = _mid3(p2, p3)
    m31 = _mid3(p3, p1)
    c = _centroid3(p1, p2, p3)
    n = _triangle_normal(p1, p2, p3)
    edge = (_norm3(_sub3(p2, p1)) + _norm3(_sub3(p3, p2)) + _norm3(_sub3(p1, p3))) / 3
    multiplier = randomized ? (0.65 + 0.7 * _hash01(seed, generation, face_index, 1)) : 1.0
    apex = _add3(c, _mul3(displacement_ratio * edge * multiplier, n))
    triangles = [
        (p1, m12, m31),
        (m12, p2, m23),
        (m31, m23, p3),
        (m12, m23, apex),
        (m23, m31, apex),
        (m31, m12, apex),
    ]
    return [_orient_outward(t...) for t in triangles]
end

function _mesh_from_triangles(triangles)
    vertices = Point3[]
    faces = NTuple{3,Int}[]
    for tri in triangles
        i1 = length(vertices) + 1
        push!(vertices, tri[1], tri[2], tri[3])
        push!(faces, (i1, i1 + 1, i1 + 2))
    end
    return SurfaceMesh(vertices, faces)
end

function _mesh_volume(mesh::SurfaceMesh)
    total = 0.0
    for face in mesh.faces
        p1, p2, p3 = (mesh.vertices[i] for i in face)
        total += _dot3(p1, _cross3(p2, p3)) / 6
    end
    return abs(total)
end

function _mesh_surface_area(mesh::SurfaceMesh)
    total = 0.0
    for face in mesh.faces
        p1, p2, p3 = (mesh.vertices[i] for i in face)
        total += 0.5 * _norm3(_cross3(_sub3(p2, p1), _sub3(p3, p1)))
    end
    return total
end

function _scaled_mesh(mesh::SurfaceMesh, factor)
    return SurfaceMesh([_mul3(factor, p) for p in mesh.vertices], mesh.faces)
end

"""
    generate_koch_mesh(shape)

Generate the closed triangular mesh for a `KochIrregularParticle`.
"""
function generate_koch_mesh(shape::KochIrregularParticle)
    initial = _koch_initial_mesh(shape.base_radius)
    triangles = [(initial.vertices[f[1]], initial.vertices[f[2]], initial.vertices[f[3]])
        for f in initial.faces]
    for gen in 1:shape.generation
        next_triangles = Vector{NTuple{3,Point3}}()
        sizehint!(next_triangles, 6 * length(triangles))
        for (face_index, tri) in enumerate(triangles)
            append!(next_triangles, _koch_expand_triangle(tri[1], tri[2], tri[3],
                shape.displacement_ratio, shape.randomized, shape.seed, gen, face_index))
        end
        triangles = next_triangles
    end
    mesh = _mesh_from_triangles(triangles)
    if shape.normalize_volume
        target = _mesh_volume(initial)
        current = _mesh_volume(mesh)
        current > 0 && return _scaled_mesh(mesh, (target / current)^(1 / 3))
    end
    return mesh
end

to_mesh(shape::KochIrregularParticle; resolution=:medium) = generate_koch_mesh(shape)
volume(shape::KochIrregularParticle) = _mesh_volume(generate_koch_mesh(shape))
surface_area(shape::KochIrregularParticle) = _mesh_surface_area(generate_koch_mesh(shape))

function bounding_box(shape::KochIrregularParticle)
    mesh = generate_koch_mesh(shape)
    return _bbox_from_points(mesh.vertices)
end

function surface_points(shape::KochIrregularParticle; npoints=0, ntheta=32, nphi=64)
    mesh = generate_koch_mesh(shape)
    if npoints <= 0 || npoints >= length(mesh.vertices)
        return mesh.vertices
    end
    step = max(1, cld(length(mesh.vertices), npoints))
    return mesh.vertices[1:step:min(end, step * npoints)]
end

function normal_vectors(shape::KochIrregularParticle; npoints=0, ntheta=32, nphi=64)
    mesh = generate_koch_mesh(shape)
    normals = [_triangle_normal(mesh.vertices[f[1]], mesh.vertices[f[2]], mesh.vertices[f[3]])
        for f in mesh.faces]
    if npoints <= 0 || npoints >= length(normals)
        return normals
    end
    step = max(1, cld(length(normals), npoints))
    return normals[1:step:min(end, step * npoints)]
end

function _ray_triangle_intersection(origin, direction, p1, p2, p3)
    eps_ray = 1e-10
    edge1 = _sub3(p2, p1)
    edge2 = _sub3(p3, p1)
    h = _cross3(direction, edge2)
    a = _dot3(edge1, h)
    abs(a) < eps_ray && return false
    f = inv(a)
    s = _sub3(origin, p1)
    u = f * _dot3(s, h)
    (u < -eps_ray || u > 1 + eps_ray) && return false
    q = _cross3(s, edge1)
    v = f * _dot3(direction, q)
    (v < -eps_ray || u + v > 1 + eps_ray) && return false
    t = f * _dot3(edge2, q)
    return t > eps_ray
end

function contains(shape::KochIrregularParticle, x::Real, y::Real, z::Real)
    mesh = generate_koch_mesh(shape)
    origin = (Float64(x), Float64(y), Float64(z))
    direction = _normalize3((1.0, 0.3713906763541037, 0.21728689675164017))
    hits = 0
    for face in mesh.faces
        if _ray_triangle_intersection(origin, direction,
                mesh.vertices[face[1]], mesh.vertices[face[2]], mesh.vertices[face[3]])
            hits += 1
        end
    end
    return isodd(hits)
end
