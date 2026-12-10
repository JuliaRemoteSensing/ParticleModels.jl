# ── Heterogeneous Multi-Particle Ensemble / Discrete Random Media Container ──

"""
    ParticleEnsemble(particles, positions; rotations=nothing, metadata=Dict())
    ParticleEnsemble(radii, positions, medium; metadata=Dict())

General heterogeneous multi-particle cluster / discrete random medium container
pairing a list of constituent [`Particle`](@ref) objects with 3D center
`positions` and optional Z-Y-Z Euler `rotations` `(α, β, γ)` in radians.

Designed to ingest dense random media (e.g., from `DiscreteRandomMediaGen.jl`
or MSTM sphere packings) and feed directly into `TransitionMatrices.jl` STMM
(`cluster_transition_matrix`, `cluster_scattering_properties`, `ClusterShape`),
`STMMRunner.jl`, and `PolarizedBRF.jl`.
"""
struct ParticleEnsemble
    particles::Vector{Particle}
    positions::Vector{Point3}
    rotations::Vector{NTuple{3,Float64}}
    metadata::Dict{Symbol,Any}
end

function ParticleEnsemble(particles::AbstractVector{<:Particle},
        positions::AbstractVector;
        rotations::Union{Nothing,AbstractVector}=nothing,
        metadata=Dict{Symbol,Any}())
    n = length(particles)
    n >= 1 || throw(ArgumentError("ParticleEnsemble requires at least one particle"))
    length(positions) == n ||
        throw(ArgumentError("positions length ($(length(positions))) must match particles ($n)"))
    pts = Point3[_point3(p) for p in positions]
    for (i, p) in enumerate(pts)
        all(isfinite, p) || throw(ArgumentError("position $i contains non-finite coordinates $p"))
    end
    rots = if rotations === nothing
        fill((0.0, 0.0, 0.0), n)
    else
        length(rotations) == n ||
            throw(ArgumentError("rotations length ($(length(rotations))) must match particles ($n)"))
        rvec = NTuple{3,Float64}[]
        sizehint!(rvec, n)
        for (i, r) in enumerate(rotations)
            rt = (Float64(r[1]), Float64(r[2]), Float64(r[3]))
            all(isfinite, rt) || throw(ArgumentError("rotation $i contains non-finite angles $rt"))
            push!(rvec, rt)
        end
        rvec
    end
    pvec = Particle[p for p in particles]
    return ParticleEnsemble(pvec, pts, rots, Dict{Symbol,Any}(metadata))
end

function ParticleEnsemble(radii::AbstractVector{<:Real}, positions::AbstractVector,
        medium::AbstractMediumModel; metadata=Dict{Symbol,Any}())
    length(radii) == length(positions) ||
        throw(ArgumentError("radii length ($(length(radii))) must match positions ($(length(positions)))"))
    parts = [Particle(Sphere(r), medium) for r in radii]
    return ParticleEnsemble(parts, positions; metadata=metadata)
end

Base.length(ens::ParticleEnsemble) = length(ens.particles)

function _monomer_circumradius(shape::AbstractParticleShape)
    if shape isa Sphere
        return shape.radius
    elseif shape isa Spheroid
        return max(shape.a, shape.c)
    elseif shape isa Ellipsoid
        return max(shape.a, shape.b, shape.c)
    elseif shape isa Cylinder
        return hypot(shape.radius, 0.5 * shape.height)
    elseif shape isa HexagonalPrism
        return hypot(shape.basal_radius, 0.5 * shape.height)
    elseif shape isa HexagonalBullet
        return max(hypot(shape.basal_radius, 0.5 * shape.column_length),
            0.5 * shape.column_length + shape.tip_length)
    elseif shape isa HollowHexagonalColumn
        return hypot(shape.basal_radius, 0.5 * shape.height)
    elseif shape isa SuperSpheroid
        if shape.n >= 1.0
            return max(shape.a, shape.c)
        end
        q = 2.0 / (1.0 - shape.n)
        return (2.0 * shape.a^q + shape.c^q)^(1.0 / q)
    elseif shape isa ChebyshevParticle
        return shape.r0 * (1.0 + abs(shape.epsilon))
    elseif shape isa BeardChuangRaindrop
        return maximum(radius_at(shape, π * i / 180) for i in 0:180)
    elseif shape isa ConicalGraupel
        return max(shape.radius, shape.cone_height)
    elseif shape isa FractalAggregate
        return maximum(hypot(p...) for p in shape.positions) + shape.monomer_radius
    elseif shape isa RotatedShape
        return _monomer_circumradius(shape.shape)
    elseif shape isa ScaledShape
        return shape.factor * _monomer_circumradius(shape.shape)
    elseif shape isa TranslatedShape
        return hypot(shape.offset...) + _monomer_circumradius(shape.shape)
    end
    lo, hi = bounding_box(shape)
    rm = 0.0
    for x in (lo[1], hi[1]), y in (lo[2], hi[2]), z in (lo[3], hi[3])
        r = hypot(x, y, z)
        r > rm && (rm = r)
    end
    return rm
end

volume(ens::ParticleEnsemble) = sum(volume(p.shape) for p in ens.particles)

function bounding_box(ens::ParticleEnsemble)
    xmin, ymin, zmin = Inf, Inf, Inf
    xmax, ymax, zmax = -Inf, -Inf, -Inf
    for i in eachindex(ens.particles)
        sh = ens.particles[i].shape
        a, b, g = ens.rotations[i]
        if a != 0.0 || b != 0.0 || g != 0.0
            sh = rotate(sh, _rot_zyz_matrix(a, b, g))
        end
        lo, hi = bounding_box(translate(sh, ens.positions[i]))
        lo[1] < xmin && (xmin = lo[1])
        lo[2] < ymin && (ymin = lo[2])
        lo[3] < zmin && (zmin = lo[3])
        hi[1] > xmax && (xmax = hi[1])
        hi[2] > ymax && (ymax = hi[2])
        hi[3] > zmax && (zmax = hi[3])
    end
    return ((xmin, ymin, zmin), (xmax, ymax, zmax))
end

"""
    minimum_gap(ens::ParticleEnsemble) -> Float64

Return the minimum surface-to-surface gap ``\\min_{i<j}(|\\mathbf{r}_i - \\mathbf{r}_j| - R_i - R_j)``
between monomer circumscribing spheres in `ens` (`Inf` for a single monomer;
negative values indicate overlapping circumscribing spheres).
"""
function minimum_gap(ens::ParticleEnsemble)
    n = length(ens.particles)
    n <= 1 && return Inf
    rads = [_monomer_circumradius(p.shape) for p in ens.particles]
    gmin = Inf
    @inbounds for i in 1:(n - 1), j in (i + 1):n
        d = hypot(ens.positions[i][1] - ens.positions[j][1],
                  ens.positions[i][2] - ens.positions[j][2],
                  ens.positions[i][3] - ens.positions[j][3])
        g = d - rads[i] - rads[j]
        g < gmin && (gmin = g)
    end
    return gmin
end

"""
    is_non_overlapping(ens::ParticleEnsemble; tol=1e-12) -> Bool

Return `true` if all monomer circumscribing spheres in `ens` are pairwise
non-overlapping within relative tolerance `tol` (required by STMM).
"""
function is_non_overlapping(ens::ParticleEnsemble; tol::Real=1e-12)
    tf = Float64(tol)
    (isfinite(tf) && 0.0 <= tf < 1.0) ||
        throw(ArgumentError("tol must be finite and in [0, 1) (got $tol)"))
    n = length(ens.particles)
    n <= 1 && return true
    rads = [_monomer_circumradius(p.shape) for p in ens.particles]
    @inbounds for i in 1:(n - 1), j in (i + 1):n
        d = hypot(ens.positions[i][1] - ens.positions[j][1],
                  ens.positions[i][2] - ens.positions[j][2],
                  ens.positions[i][3] - ens.positions[j][3])
        if d < (rads[i] + rads[j]) * (1.0 - tf)
            return false
        end
    end
    return true
end

"""
    volume_fraction(ens::ParticleEnsemble; domain_volume=nothing) -> Float64

Return the solid volume filling fraction `volume(ens) / domain_volume`. When
`domain_volume === nothing`, uses the volume of the ensemble's axis-aligned
bounding box.
"""
function volume_fraction(ens::ParticleEnsemble; domain_volume::Union{Nothing,Real}=nothing)
    v_dom = if domain_volume === nothing
        lo, hi = bounding_box(ens)
        (hi[1] - lo[1]) * (hi[2] - lo[2]) * (hi[3] - lo[3])
    else
        _require_positive("domain_volume", domain_volume)
    end
    return volume(ens) / v_dom
end

function _rot_zyz_matrix(a::Float64, b::Float64, g::Float64)
    ca, sa = cos(a), sin(a)
    cb, sb = cos(b), sin(b)
    cg, sg = cos(g), sin(g)
    return [
        ca * cb * cg - sa * sg   -ca * cb * sg - sa * cg   ca * sb;
        sa * cb * cg + ca * sg   -sa * cb * sg + ca * cg   sa * sb;
        -sb * cg                  sb * sg                  cb
    ]
end

function to_mesh(ens::ParticleEnsemble; resolution=:low)
    meshes = SurfaceMesh[]
    sizehint!(meshes, length(ens.particles))
    for i in eachindex(ens.particles)
        sh = ens.particles[i].shape
        a, b, g = ens.rotations[i]
        if a != 0.0 || b != 0.0 || g != 0.0
            sh = rotate(sh, _rot_zyz_matrix(a, b, g))
        end
        push!(meshes, to_mesh(translate(sh, ens.positions[i]); resolution=resolution))
    end
    return _merge_meshes(meshes)
end
