"""
    SnowAggregate(; monomer_count=12, monomer_radius=0.18, cluster_radius=1.0,
        seed=1, monomer=:hexagonal_prism)

Random aggregate of small ice-crystal monomers. The first monomer is placed at
the origin and later monomers are placed reproducibly within a cluster radius.
"""
struct SnowAggregate <: AbstractParticleShape
    monomers::Vector{AbstractParticleShape}
    seed::Int
end

function _aggregate_direction(seed, i)
    z = 2 * _hash01_grs(seed, i, 1, 1) - 1
    phi = 2pi * _hash01_grs(seed, i, 2, 1)
    rxy = sqrt(max(0.0, 1 - z * z))
    return (rxy * cos(phi), rxy * sin(phi), z)
end

function _aggregate_monomer(kind::Symbol, radius, i)
    if kind == :hexagonal_prism
        height = radius * (0.65 + 0.45 * _hash01_grs(17, i, 3, 1))
        return HexagonalPrism(radius, height)
    elseif kind == :spheroid
        c = radius * (0.65 + 0.55 * _hash01_grs(19, i, 4, 1))
        return Spheroid(radius, c)
    elseif kind == :sphere
        return Sphere(radius)
    end
    throw(ArgumentError("unknown aggregate monomer kind $kind"))
end

function SnowAggregate(; monomer_count::Integer=12, monomer_radius::Real=0.18,
        cluster_radius::Real=1.0, seed::Integer=1, monomer::Symbol=:hexagonal_prism)
    count = Int(monomer_count)
    count >= 1 || throw(ArgumentError("monomer_count must be positive"))
    radius = _require_positive("monomer_radius", monomer_radius)
    cluster = _require_positive("cluster_radius", cluster_radius)
    parts = AbstractParticleShape[]
    for i in 1:count
        base = _aggregate_monomer(monomer, radius * (0.8 + 0.4 * _hash01_grs(seed, i, 5, 1)), i)
        if i == 1
            push!(parts, base)
        else
            direction = _aggregate_direction(seed, i)
            distance = cluster * _hash01_grs(seed, i, 6, 1)^(1 / 3)
            offset = _mul3(distance, direction)
            push!(parts, translate(base, offset))
        end
    end
    return SnowAggregate(parts, Int(seed))
end

contains(shape::SnowAggregate, x::Real, y::Real, z::Real) =
    any(m -> contains(m, x, y, z), shape.monomers)

volume(shape::SnowAggregate) = sum(volume(m) for m in shape.monomers)
surface_area(shape::SnowAggregate) = sum(surface_area(m) for m in shape.monomers)

function bounding_box(shape::SnowAggregate)
    boxes = [bounding_box(m) for m in shape.monomers]
    lows = first.(boxes)
    highs = last.(boxes)
    return (
        (minimum(p[1] for p in lows), minimum(p[2] for p in lows), minimum(p[3] for p in lows)),
        (maximum(p[1] for p in highs), maximum(p[2] for p in highs), maximum(p[3] for p in highs)),
    )
end

function _merge_meshes(meshes)
    vertices = Point3[]
    faces = NTuple{3,Int}[]
    for mesh in meshes
        offset = length(vertices)
        append!(vertices, mesh.vertices)
        append!(faces, ((f[1] + offset, f[2] + offset, f[3] + offset) for f in mesh.faces))
    end
    return SurfaceMesh(vertices, faces)
end

to_mesh(shape::SnowAggregate; resolution=:medium) =
    _merge_meshes(to_mesh(m; resolution=resolution) for m in shape.monomers)

surface_points(shape::SnowAggregate; ntheta=32, nphi=64) =
    to_mesh(shape; resolution=(ntheta, nphi)).vertices

normal_vectors(shape::SnowAggregate; ntheta=32, nphi=64) =
    [_normalize3(p) for p in surface_points(shape; ntheta=ntheta, nphi=nphi)]

"""
    MeltingSnowflake(aggregate; melt_fraction=0.2)

Geometry wrapper for a melting snow aggregate. Medium composition is handled by
`MeltingParticleMedium`.
"""
struct MeltingSnowflake{A<:SnowAggregate} <: AbstractParticleShape
    aggregate::A
    melt_fraction::Float64
end

function MeltingSnowflake(aggregate::SnowAggregate=SnowAggregate(); melt_fraction::Real=0.2)
    f = Float64(melt_fraction)
    0 <= f <= 1 || throw(ArgumentError("melt_fraction must be between 0 and 1"))
    return MeltingSnowflake{typeof(aggregate)}(aggregate, f)
end

contains(shape::MeltingSnowflake, x::Real, y::Real, z::Real) =
    contains(shape.aggregate, x, y, z)
volume(shape::MeltingSnowflake) = volume(shape.aggregate)
surface_area(shape::MeltingSnowflake) = surface_area(shape.aggregate)
bounding_box(shape::MeltingSnowflake) = bounding_box(shape.aggregate)
to_mesh(shape::MeltingSnowflake; resolution=:medium) =
    to_mesh(shape.aggregate; resolution=resolution)
surface_points(shape::MeltingSnowflake; kwargs...) = surface_points(shape.aggregate; kwargs...)
normal_vectors(shape::MeltingSnowflake; kwargs...) = normal_vectors(shape.aggregate; kwargs...)
