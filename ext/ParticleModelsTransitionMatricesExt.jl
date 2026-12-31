module ParticleModelsTransitionMatricesExt

import ParticleModels
import TransitionMatrices

function _tm_refractive_index(eps_particle::Number, epsilon_medium::Number;
        passive::Bool=true)
    m = ParticleModels.epsilon_to_refractive_index(
        ComplexF64(eps_particle) / ComplexF64(epsilon_medium),
    )
    # TransitionMatrices.jl uses Mishchenko's e^{-iωt} convention where passive
    # absorbing media satisfy Im(m) >= 0, whereas ParticleModels.jl allows
    # engineering e^{+iωt} permittivities with Im(ε) <= 0.
    return passive ? complex(real(m), abs(imag(m))) : m
end

function _relative_refractive_index(particle::ParticleModels.Particle;
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true)
    eps_particle = ParticleModels.epsilon_at(particle.medium, 0.0, 0.0, 0.0,
        frequency, temperature)
    return _tm_refractive_index(eps_particle, epsilon_medium; passive=passive)
end

function _shape_rmax(shape::ParticleModels.AbstractParticleShape)
    if shape isa ParticleModels.Sphere
        return shape.radius
    elseif shape isa ParticleModels.Spheroid
        return max(shape.a, shape.c)
    elseif shape isa ParticleModels.Ellipsoid
        return max(shape.a, shape.b, shape.c)
    elseif shape isa ParticleModels.Cylinder
        return hypot(shape.radius, 0.5 * shape.height)
    elseif shape isa ParticleModels.HexagonalPrism
        return hypot(shape.basal_radius, 0.5 * shape.height)
    elseif shape isa ParticleModels.ChebyshevParticle
        return shape.r0 * (1.0 + abs(shape.epsilon))
    elseif shape isa ParticleModels.BeardChuangRaindrop
        return maximum(ParticleModels.radius_at(shape, π * i / 180) for i in 0:180)
    elseif shape isa ParticleModels.CFDRaindrop
        return maximum(shape.radii)
    elseif shape isa ParticleModels.ConicalGraupel
        return max(shape.radius, shape.cone_height)
    elseif shape isa ParticleModels.FractalAggregate
        return maximum(hypot(p...) for p in shape.positions) + shape.monomer_radius
    end
    # Use medium mesh with 1.5% safety margin so IITM radial grid never clips surface maxima
    try
        mesh = ParticleModels.to_mesh(shape; resolution=:medium)
        if !isempty(mesh.vertices)
            return 1.015 * maximum(hypot(v...) for v in mesh.vertices)
        end
    catch
    end
    lo, hi = ParticleModels.bounding_box(shape)
    rm = 0.0
    for x in (lo[1], hi[1]), y in (lo[2], hi[2]), z in (lo[3], hi[3])
        r = hypot(x, y, z)
        r > rm && (rm = r)
    end
    return rm
end

"""
    ParticleModelShape(particle; frequency=0.0, temperature=293.15,
                       epsilon_medium=1.0+0im, passive=true)

Generic `TransitionMatrices.AbstractShape{Float64, ComplexF64}` wrapper for any
`ParticleModels.Particle` (including irregular snow crystals, rough particles,
overlapping aggregates, and radially/spatially inhomogeneous media) enabling
direct T-matrix calculation via `TransitionMatrices.IITM`.
"""
struct ParticleModelShape{P<:ParticleModels.Particle} <:
       TransitionMatrices.AbstractShape{Float64,ComplexF64}
    particle::P
    frequency::Float64
    temperature::Float64
    epsilon_medium::ComplexF64
    passive::Bool
    r_max::Float64
    r_v::Float64
end

function ParticleModelShape(particle::P; frequency::Real=0.0,
        temperature::Real=293.15, epsilon_medium::Number=1.0 + 0im,
        passive::Bool=true) where {P<:ParticleModels.Particle}
    rm = _shape_rmax(particle.shape)
    rv = Float64(ParticleModels.equivalent_radius(particle.shape))
    return ParticleModelShape{P}(particle, Float64(frequency), Float64(temperature),
        ComplexF64(epsilon_medium), Bool(passive), rm, rv)
end

TransitionMatrices.rmax(s::ParticleModelShape) = s.r_max
TransitionMatrices.rmin(::ParticleModelShape) = 0.0
TransitionMatrices.volume_equivalent_radius(s::ParticleModelShape) = s.r_v
TransitionMatrices.has_symmetric_plane(::ParticleModelShape) = false

function TransitionMatrices.refractive_index(s::ParticleModelShape, x)
    x1, x2, x3 = Float64(x[1]), Float64(x[2]), Float64(x[3])
    ParticleModels.contains(s.particle.shape, x1, x2, x3) || return one(ComplexF64)
    eps_loc = ParticleModels.epsilon_at(s.particle.medium, x1, x2, x3,
        s.frequency, s.temperature)
    return _tm_refractive_index(eps_loc, s.epsilon_medium; passive=s.passive)
end

# ── Homogeneous analytic shapes ───────────────────────────────────────────────

_homogeneous_shape(shape::ParticleModels.Sphere, m::ComplexF64) =
    TransitionMatrices.Spheroid(shape.radius, shape.radius, m)

_homogeneous_shape(shape::ParticleModels.Spheroid, m::ComplexF64) =
    TransitionMatrices.Spheroid(shape.a, shape.c, m)

_homogeneous_shape(shape::ParticleModels.Ellipsoid, m::ComplexF64) =
    TransitionMatrices.SuperEllipsoid(shape.a, shape.b, shape.c, 1.0, 1.0, m)

_homogeneous_shape(shape::ParticleModels.Cylinder, m::ComplexF64) =
    TransitionMatrices.Cylinder(shape.radius, shape.height, m)

_homogeneous_shape(shape::ParticleModels.HexagonalPrism, m::ComplexF64) =
    TransitionMatrices.Prism(6, shape.basal_radius, shape.height, m)

_homogeneous_shape(shape::ParticleModels.ChebyshevParticle, m::ComplexF64) =
    TransitionMatrices.Chebyshev(shape.r0, shape.epsilon, shape.n, m)

_homogeneous_shape(shape::ParticleModels.SuperSpheroid, m::ComplexF64) =
    TransitionMatrices.SuperSpheroid(shape.a, shape.c, shape.n, m)

_homogeneous_shape(shape::ParticleModels.HexagonalBullet, m::ComplexF64) =
    TransitionMatrices.Bullet(6, shape.basal_radius, shape.column_length, shape.tip_length, m)

_homogeneous_shape(::ParticleModels.AbstractParticleShape, ::ComplexF64) = nothing

function ParticleModels._to_transition_matrices_shape_ext(::Module,
        particle::ParticleModels.Particle{S,<:ParticleModels.HomogeneousMedium};
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true) where
        {S<:Union{ParticleModels.Sphere,ParticleModels.Spheroid,ParticleModels.Ellipsoid,
            ParticleModels.Cylinder,ParticleModels.HexagonalPrism,
            ParticleModels.ChebyshevParticle,ParticleModels.SuperSpheroid,
            ParticleModels.HexagonalBullet}}
    m = _relative_refractive_index(particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium, passive=passive)
    return _homogeneous_shape(particle.shape, m)
end

function ParticleModels._to_transition_matrices_shape_ext(::Module,
        particle::ParticleModels.Particle{<:ParticleModels.FractalAggregate,<:ParticleModels.HomogeneousMedium};
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true)
    m = _relative_refractive_index(particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium, passive=passive)
    a = particle.shape.monomer_radius
    sp = TransitionMatrices.Spheroid(a, a, m)
    shapes = fill(sp, length(particle.shape.positions))
    return TransitionMatrices.ClusterShape(shapes, copy(particle.shape.positions))
end

# ── Core-shell spheres & spheroids ────────────────────────────────────────────

function ParticleModels._to_transition_matrices_shape_ext(::Module,
        particle::ParticleModels.Particle{ParticleModels.Sphere,<:ParticleModels.CoreShellMedium};
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true)
    R = particle.shape.radius
    rc = particle.medium.core_radius
    if rc < R
        m_core = _tm_refractive_index(
            ParticleModels.epsilon(particle.medium.core, frequency, temperature),
            epsilon_medium; passive=passive)
        m_shell = _tm_refractive_index(
            ParticleModels.epsilon(particle.medium.shell, frequency, temperature),
            epsilon_medium; passive=passive)
        return TransitionMatrices.CoreShellShape(
            TransitionMatrices.Spheroid(R, R, m_shell),
            TransitionMatrices.Spheroid(rc, rc, m_core),
        )
    end
    return ParticleModelShape(particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium, passive=passive)
end

function ParticleModels._to_transition_matrices_shape_ext(::Module,
        particle::ParticleModels.Particle{ParticleModels.Spheroid,<:ParticleModels.CoreShellMedium};
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true)
    a, c = particle.shape.a, particle.shape.c
    rc = particle.medium.core_radius
    if rc < min(a, c)
        m_core = _tm_refractive_index(
            ParticleModels.epsilon(particle.medium.core, frequency, temperature),
            epsilon_medium; passive=passive)
        m_shell = _tm_refractive_index(
            ParticleModels.epsilon(particle.medium.shell, frequency, temperature),
            epsilon_medium; passive=passive)
        return TransitionMatrices.CoreShellShape(
            TransitionMatrices.Spheroid(a, c, m_shell),
            TransitionMatrices.Spheroid(rc, rc, m_core),
        )
    end
    return ParticleModelShape(particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium, passive=passive)
end

# ── Non-overlapping SnowAggregate -> ClusterShape (else ParticleModelShape) ───

function _unwrap_translated(s::ParticleModels.AbstractParticleShape)
    offset = (0.0, 0.0, 0.0)
    cur = s
    while cur isa ParticleModels.TranslatedShape
        offset = (offset[1] + cur.offset[1], offset[2] + cur.offset[2], offset[3] + cur.offset[3])
        cur = cur.shape
    end
    return cur, offset
end

function ParticleModels._to_transition_matrices_shape_ext(::Module,
        particle::ParticleModels.Particle{<:ParticleModels.SnowAggregate,<:ParticleModels.HomogeneousMedium};
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true)
    m = _relative_refractive_index(particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium, passive=passive)
    tm_shapes = TransitionMatrices.AbstractShape[]
    positions = NTuple{3,Float64}[]
    convertible = true
    for mon in particle.shape.monomers
        base, pos = _unwrap_translated(mon)
        tms = _homogeneous_shape(base, m)
        if tms === nothing
            convertible = false
            break
        end
        push!(tm_shapes, tms)
        push!(positions, pos)
    end
    if convertible && !isempty(tm_shapes)
        rads = [Float64(TransitionMatrices.rmax(s)) for s in tm_shapes]
        non_overlapping = true
        for i in eachindex(tm_shapes), j in (i + 1):lastindex(tm_shapes)
            d = hypot(positions[i][1] - positions[j][1],
                positions[i][2] - positions[j][2],
                positions[i][3] - positions[j][3])
            if d <= rads[i] + rads[j]
                non_overlapping = false
                break
            end
        end
        if non_overlapping
            return TransitionMatrices.ClusterShape(tm_shapes, positions)
        end
    end
    return ParticleModelShape(particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium, passive=passive)
end

# ── Universal fallback for arbitrary / inhomogeneous ParticleModels particles ─

function ParticleModels._to_transition_matrices_shape_ext(::Module,
        particle::ParticleModels.Particle;
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true)
    return ParticleModelShape(particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium, passive=passive)
end

# ── Peer-like TransitionMatrices solver methods on ParticleModels.Particle ────

function TransitionMatrices.recommend_solver(particle::ParticleModels.Particle, λ::Real;
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true, kwargs...)
    tm_shape = ParticleModels.to_transition_matrices_shape(particle;
        frequency=frequency, temperature=temperature,
        epsilon_medium=epsilon_medium, passive=passive)
    return TransitionMatrices.recommend_solver(tm_shape, λ; kwargs...)
end

function TransitionMatrices.transition_matrix(particle::ParticleModels.Particle, λ::Real,
        slv::TransitionMatrices.AbstractSolver;
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true, kwargs...)
    tm_shape = ParticleModels.to_transition_matrices_shape(particle;
        frequency=frequency, temperature=temperature,
        epsilon_medium=epsilon_medium, passive=passive)
    return TransitionMatrices.transition_matrix(tm_shape, λ, slv; kwargs...)
end

# ── ParticleEnsemble -> ClusterShape / cluster_transition_matrix / QMC ────────

function ParticleModels._to_transition_matrices_shape_ext(::Module,
        ens::ParticleModels.ParticleEnsemble;
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true)
    any(r -> r != (0.0, 0.0, 0.0), ens.rotations) &&
        throw(ArgumentError("ParticleEnsemble contains rotated monomers; pass it directly to `cluster_transition_matrix(ens, λ, nₘₐₓ)` or `cluster_scattering_properties(ens, λ)`"))
    tm_shapes = TransitionMatrices.AbstractShape[
        ParticleModels.to_transition_matrices_shape(p; frequency=frequency,
            temperature=temperature, epsilon_medium=epsilon_medium, passive=passive)
        for p in ens.particles
    ]
    return TransitionMatrices.ClusterShape(tm_shapes, copy(ens.positions))
end

function _solve_ensemble_monomers(ens::ParticleModels.ParticleEnsemble, λ::Real;
        monomer_solver=nothing, frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true,
        check_overlap::Bool=true,
        backend::TransitionMatrices.AbstractComputeBackend=TransitionMatrices.CPUBackend())
    n = length(ens.particles)
    solvers = monomer_solver isa AbstractVector ? monomer_solver : fill(monomer_solver, n)
    length(solvers) == n ||
        throw(ArgumentError("monomer_solver length ($(length(solvers))) must match ensemble ($n)"))
    tm_shapes = Vector{TransitionMatrices.AbstractShape}(undef, n)
    rads = Vector{Float64}(undef, n)
    for i in 1:n
        tm_shape = ParticleModels.to_transition_matrices_shape(ens.particles[i];
            frequency=frequency, temperature=temperature,
            epsilon_medium=epsilon_medium, passive=passive)
        tm_shapes[i] = tm_shape
        rads[i] = Float64(TransitionMatrices.rmax(tm_shape))
    end
    if check_overlap
        for i in 1:(n - 1), j in (i + 1):n
            d = hypot(ens.positions[i][1] - ens.positions[j][1],
                      ens.positions[i][2] - ens.positions[j][2],
                      ens.positions[i][3] - ens.positions[j][3])
            if d < (rads[i] + rads[j]) * (1.0 - 1e-12)
                throw(ArgumentError("Constituent circumscribing spheres $i and $j overlap (distance $d < $(rads[i] + rads[j]))"))
            end
        end
    end

    cache = Dict{Any,TransitionMatrices.AbstractTransitionMatrix}()
    Ts = Vector{TransitionMatrices.AbstractTransitionMatrix}(undef, n)
    for i in 1:n
        tm_shape = tm_shapes[i]
        slv_i = solvers[i] === nothing ?
            TransitionMatrices.recommend_solver(tm_shape, λ; backend=backend) :
            solvers[i]
        key = isbitstype(typeof(tm_shape)) ? (tm_shape, slv_i) : (objectid(ens.particles[i]), slv_i)
        T_base = get!(cache, key) do
            if slv_i isa Union{TransitionMatrices.IITM,TransitionMatrices.ConformalIITM,
                    TransitionMatrices.SurfaceIntegral,TransitionMatrices.AdaptiveSurfaceIntegral}
                TransitionMatrices.transition_matrix(tm_shape, λ, slv_i; backend=backend)
            else
                TransitionMatrices.transition_matrix(tm_shape, λ, slv_i)
            end
        end
        a, b, g = ens.rotations[i]
        Ts[i] = (a == 0.0 && b == 0.0 && g == 0.0) ? T_base :
            TransitionMatrices.rotate(T_base, TransitionMatrices.RotZYZ(a, b, g))
    end
    return Ts, rads
end

function TransitionMatrices.cluster_transition_matrix(ens::ParticleModels.ParticleEnsemble,
        λ::Real, nₘₐₓ::Integer;
        monomer_solver=nothing, frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true,
        check_overlap::Bool=true,
        backend::TransitionMatrices.AbstractComputeBackend=TransitionMatrices.CPUBackend(),
        kwargs...)
    Ts, rads = _solve_ensemble_monomers(ens, λ; monomer_solver=monomer_solver,
        frequency=frequency, temperature=temperature,
        epsilon_medium=epsilon_medium, passive=passive,
        check_overlap=check_overlap, backend=backend)
    return TransitionMatrices.cluster_transition_matrix(Ts, ens.positions, λ, nₘₐₓ;
        radii=rads, backend=backend, kwargs...)
end

function TransitionMatrices.cluster_scattering_properties(ens::ParticleModels.ParticleEnsemble,
        λ::Real;
        monomer_solver=nothing, frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im, passive::Bool=true,
        check_overlap::Bool=true,
        backend::TransitionMatrices.AbstractComputeBackend=TransitionMatrices.CPUBackend(),
        kwargs...)
    Ts, rads = _solve_ensemble_monomers(ens, λ; monomer_solver=monomer_solver,
        frequency=frequency, temperature=temperature,
        epsilon_medium=epsilon_medium, passive=passive,
        check_overlap=check_overlap, backend=backend)
    return TransitionMatrices.cluster_scattering_properties(Ts, ens.positions, λ;
        radii=rads, backend=backend, kwargs...)
end

function TransitionMatrices.orientation_average(𝐓::TransitionMatrices.AbstractTransitionMatrix,
        fo::ParticleModels.FixedOrientation; kwargs...)
    return TransitionMatrices.rotate(𝐓, TransitionMatrices.RotZYZ(fo.alpha, fo.beta, fo.gamma))
end

end
