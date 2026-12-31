function _tm_shape_parameters(shape::Sphere)
    return (kind=:sphere, radius=shape.radius)
end

function _tm_shape_parameters(shape::LatticeShape)
    return (kind=:lattice, dx=shape.dx, origin=shape.origin,
        cells=sort!(collect(shape.cells)))
end

function _tm_shape_parameters(shape::Spheroid)
    return (kind=:spheroid, a=shape.a, c=shape.c)
end

function _tm_shape_parameters(shape::Ellipsoid)
    return (kind=:ellipsoid, a=shape.a, b=shape.b, c=shape.c)
end

function _tm_shape_parameters(shape::Cylinder)
    return (kind=:cylinder, radius=shape.radius, height=shape.height)
end

function _tm_shape_parameters(shape::HexagonalPrism)
    return (kind=:hexagonal_prism, basal_radius=shape.basal_radius, height=shape.height)
end

function _tm_shape_parameters(shape::GaussianRandomSphere)
    return (
        kind=:star_shaped,
        model=:gaussian_random_sphere,
        r0=shape.r0,
        sigma=shape.sigma,
        correlation_angle=shape.correlation_angle,
        lmax=shape.lmax,
        seed=shape.seed,
        surface_points=surface_points(shape; ntheta=48, nphi=96),
    )
end

function _tm_shape_parameters(shape::RandomHarmonicParticle)
    return (
        kind=:star_shaped,
        model=:random_harmonic_particle,
        r0=shape.r0,
        lmax=shape.lmax,
        surface_points=surface_points(shape; ntheta=48, nphi=96),
    )
end

function _tm_shape_parameters(shape::RoughSpheroid)
    return (
        kind=:star_shaped,
        model=:rough_spheroid,
        a=shape.a,
        c=shape.c,
        surface_points=surface_points(shape; ntheta=48, nphi=96),
    )
end

function _tm_shape_parameters(shape::RoughHexagonalPrism)
    return (
        kind=:star_shaped,
        model=:rough_hexagonal_prism,
        basal_radius=shape.basal_radius,
        height=shape.height,
        surface_points=surface_points(shape; ntheta=48, nphi=96),
    )
end

function _tm_shape_parameters(shape::KochIrregularParticle)
    return (kind=:mesh, model=:koch_irregular_particle, mesh=to_mesh(shape))
end

function _tm_shape_parameters(shape::SnowAggregate)
    return (kind=:mesh, model=:snow_aggregate, mesh=to_mesh(shape; resolution=:low))
end

function _tm_shape_parameters(shape::MeltingSnowflake)
    return (kind=:mesh, model=:melting_snowflake, mesh=to_mesh(shape; resolution=:low))
end

function _tm_shape_parameters(shape::SquarePyramid)
    return (kind=:mesh, model=:square_pyramid, mesh=to_mesh(shape; resolution=:low))
end

function _tm_shape_parameters(shape::PyramidStackParticle)
    return (kind=:mesh, model=:pyramid_stack_particle, mesh=to_mesh(shape; resolution=:low))
end

function _tm_shape_parameters(shape::BulletRosette)
    return (kind=:mesh, model=:bullet_rosette, mesh=to_mesh(shape; resolution=:low))
end

function _tm_shape_parameters(shape::SectorSnowflake)
    return (kind=:mesh, model=:sector_snowflake, mesh=to_mesh(shape; resolution=:low))
end

function _tm_shape_parameters(shape::DendriteSnowflake)
    return (kind=:mesh, model=:dendrite_snowflake, mesh=to_mesh(shape; resolution=:low))
end

function _tm_shape_parameters(shape::VoronoiIrregularAggregate)
    return (kind=:mesh, model=:voronoi_irregular_aggregate,
        mesh=to_mesh(shape; resolution=:low))
end

function _tm_shape_parameters(shape::ChebyshevParticle)
    return (kind=:chebyshev, r0=shape.r0, epsilon=shape.epsilon, n=shape.n)
end

function _tm_shape_parameters(shape::SuperSpheroid)
    return (kind=:super_spheroid, a=shape.a, c=shape.c, n=shape.n)
end

function _tm_shape_parameters(shape::HexagonalBullet)
    return (kind=:hexagonal_bullet, basal_radius=shape.basal_radius,
        column_length=shape.column_length, tip_length=shape.tip_length)
end

function _tm_shape_parameters(shape::HollowHexagonalColumn)
    return (kind=:mesh, model=:hollow_hexagonal_column,
        basal_radius=shape.basal_radius, height=shape.height,
        cavity_depth=shape.cavity_depth, mesh=to_mesh(shape))
end

function _tm_shape_parameters(shape::Bipyramid)
    return (kind=:mesh, model=:bipyramid,
        sides=shape.sides, edge_length=shape.edge_length,
        half_height=shape.half_height, mesh=to_mesh(shape))
end

function _tm_shape_parameters(shape::Droxtal)
    return (kind=:mesh, model=:droxtal,
        sides=shape.sides, edge_length=shape.edge_length,
        cap_edge_length=shape.cap_edge_length,
        shaft_half_height=shape.shaft_half_height,
        total_half_height=shape.total_half_height, mesh=to_mesh(shape))
end

function _tm_shape_parameters(shape::BeardChuangRaindrop)
    return (kind=:star_shaped, model=:beard_chuang_raindrop,
        equiv_radius=shape.equiv_radius, diameter_mm=shape.diameter_mm,
        coeffs=shape.coeffs)
end

_tm_shape_parameters(shape::CFDRaindrop) =
    (kind=:star_shaped, model=:basilisk_raindrop, radii=copy(shape.radii))

function _tm_shape_parameters(shape::ConicalGraupel)
    return (kind=:star_shaped, model=:conical_graupel,
        radius=shape.radius, height=shape.height)
end

function _tm_shape_parameters(shape::FractalAggregate)
    return (kind=:cluster, model=:fractal_aggregate,
        monomer_radius=shape.monomer_radius, positions=copy(shape.positions),
        fractal_dimension=shape.fractal_dimension, prefactor=shape.prefactor)
end

"""
    to_transition_matrices(particle; frequency, temperature)

Return a dependency-light named tuple containing shape parameters and a complex
refractive index. Later milestones can map this tuple to concrete
TransitionMatrices.jl constructors or extension methods.
"""
function to_transition_matrices(particle::Particle; frequency::Real=0.0,
        temperature::Real=293.15)
    eps = epsilon_at(particle.medium, 0.0, 0.0, 0.0, frequency, temperature)
    return (
        shape=_tm_shape_parameters(particle.shape),
        epsilon=ComplexF64(eps),
        refractive_index=epsilon_to_refractive_index(eps),
        metadata=copy(particle.metadata),
        approximation=:homogeneous_center,
    )
end

function _to_transition_matrices_shape_ext(::Nothing, ::Union{Particle,ParticleEnsemble}; kwargs...)
    throw(ArgumentError("load TransitionMatrices.jl to enable concrete shape conversion: `using TransitionMatrices, ParticleModels`"))
end

"""
    to_transition_matrices_shape(particle; frequency=0.0, temperature=293.15,
                                 epsilon_medium=1.0+0im, passive=true)
    to_transition_matrices_shape(ensemble::ParticleEnsemble; ...)

Return a concrete `TransitionMatrices.jl` shape object when
`TransitionMatrices` is loaded. The method is implemented in the optional
`ParticleModelsTransitionMatricesExt` package extension so the core package has
no hard solver dependency.
"""
function to_transition_matrices_shape(x::Union{Particle,ParticleEnsemble}; kwargs...)
    ext = Base.get_extension(ParticleModels, :ParticleModelsTransitionMatricesExt)
    return _to_transition_matrices_shape_ext(ext, x; kwargs...)
end

"""
    transition_matrix_input(particle; frequency, temperature)

Return solver-ready input. Without `TransitionMatrices.jl`, this falls back to
the dependency-light named tuple returned by `to_transition_matrices`; with the
extension loaded it includes a concrete TransitionMatrices shape.
"""
function transition_matrix_input(particle::Particle; frequency::Real=0.0,
        temperature::Real=293.15, epsilon_medium::Number=1.0 + 0im)
    lightweight = to_transition_matrices(particle; frequency=frequency,
        temperature=temperature)
    ext = Base.get_extension(ParticleModels, :ParticleModelsTransitionMatricesExt)
    ext === nothing && return lightweight
    tm_shape = _to_transition_matrices_shape_ext(ext, particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium)
    return merge(lightweight, (
        transition_matrices_shape=tm_shape,
        solver_package=:TransitionMatrices,
        epsilon_medium=ComplexF64(epsilon_medium),
    ))
end
