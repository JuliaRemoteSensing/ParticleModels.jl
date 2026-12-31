module ParticleModels

import Base: contains

"""
    AbstractParticleShape

Abstract supertype for all particle geometries. Subtypes implement
[`contains`](@ref), [`volume`](@ref), [`surface_area`](@ref),
[`bounding_box`](@ref), and [`to_mesh`](@ref).
"""
abstract type AbstractParticleShape end

"""
    AbstractMediumModel

Abstract supertype for internal particle medium models evaluated via
[`epsilon_at`](@ref).
"""
abstract type AbstractMediumModel end

"""
    AbstractDielectricModel

Abstract supertype for frequency- and temperature-dependent complex relative
permittivity models evaluated via [`epsilon`](@ref).
"""
abstract type AbstractDielectricModel end

"""
    AbstractMixingModel

Abstract supertype for effective-medium dielectric mixing rules evaluated via
[`effective_permittivity`](@ref) or [`mix`](@ref).
"""
abstract type AbstractMixingModel end

"""
    AbstractParticle

Abstract supertype for complete scatterer descriptions pairing geometry and
medium (see [`Particle`](@ref)).
"""
abstract type AbstractParticle end

"""
    Particle(shape, medium; metadata=Dict{Symbol,Any}())

Container that pairs a particle geometry with an internal medium model.
"""
struct Particle{S<:AbstractParticleShape,M<:AbstractMediumModel} <: AbstractParticle
    shape::S
    medium::M
    metadata::Dict{Symbol,Any}
end

Particle(shape::S, medium::M; metadata=Dict{Symbol,Any}()) where
        {S<:AbstractParticleShape,M<:AbstractMediumModel} =
    Particle{S,M}(shape, medium, Dict{Symbol,Any}(metadata))

include("geometry/index.jl")
include("distributions/index.jl")
include("dielectrics/index.jl")
include("media/base.jl")
include("mixing/index.jl")
include("dielectrics/snow.jl")
include("media/index.jl")
include("microphysics/index.jl")
include("geometry/voxelization.jl")
include("io/index.jl")
include("adapters/index.jl")
include("validation/index.jl")
include("visualization/index.jl")

export AbstractParticleShape,
       AbstractMediumModel,
       AbstractDielectricModel,
       AbstractMixingModel,
       AbstractParticle,
       Particle,
       SurfaceMesh,
       VoxelGrid,
       LatticeShape,
       Sphere,
       Spheroid,
       Ellipsoid,
       Cylinder,
       HexagonalPrism,
       GaussianRandomSphere,
       HarmonicCoefficient,
       RandomHarmonicParticle,
       RoughSpheroid,
       RoughHexagonalPrism,
       KochIrregularParticle,
       FractalAggregate,
       BeardChuangRaindrop,
       CFDRaindrop,
       ConicalGraupel,
       ChebyshevParticle,
       SuperSpheroid,
       HexagonalBullet,
       HollowHexagonalColumn,
       Bipyramid,
       Droxtal,
       SnowAggregate,
       MeltingSnowflake,
       SquarePyramid,
       PyramidStackParticle,
       BulletRosette,
       SectorSnowflake,
       DendriteSnowflake,
       VoronoiIrregularAggregate,
       ScaledShape,
       RotatedShape,
       TranslatedShape,
       AbstractSizeDistribution,
       ExponentialPSD,
       GammaPSD,
       LogNormalPSD,
       marshall_palmer_psd,
       pdf,
       cdf,
       moment,
       total_number,
       mean_diameter,
       effective_radius,
       size_quadrature,
       AbstractOrientationDistribution,
       RandomOrientation,
       FixedOrientation,
       GaussianCantingOrientation,
       orientation_pdf,
       orientation_quadrature,
       ParticleEnsemble,
       minimum_gap,
       is_non_overlapping,
       volume_fraction,
       monomer_positions,
       radius_of_gyration,
       raindrop_axis_ratio,
       raindrop_particle,
       BasiliskRaindropResult,
       build_basilisk_image,
       simulate_raindrop,
       raindrop_snapshot,
       MassDiameterRelation,
       brown_francis_1995,
       hogan_2012,
       heymsfield_2010,
       particle_mass,
       effective_snow_density,
       snow_particle,
       lattice_melt_particle,
       rimed_snow_particle,
       melting_hail_particle,
       parse_refractive_index_table,
       load_refractive_index_table,
       ConstantPermittivity,
       AirPermittivity,
       SingleDebyeModel,
       DoubleDebyeModel,
       ColeColeModel,
       HavriliakNegamiModel,
       DrudeModel,
       LorentzModel,
       DrudeLorentzModel,
       TabulatedPermittivity,
       WaterPermittivity,
       MeissnerWentzWaterPermittivity,
       TurnerKneifelCadedduWaterPermittivity,
       IcePermittivity,
       HuffordIcePermittivity,
       SnowPermittivity,
       DobsonSoilPermittivity,
       UlabyElRayesVegetationPermittivity,
       air_permittivity,
       ice_permittivity,
       water_permittivity,
       EffectiveMedium,
       MaxwellGarnettMixing,
       BruggemanMixing,
       LooyengaMixing,
       BMAMixing,
       EMAMixing,
       WienerBoundsMixing,
       PolderVanSantenMixing,
       SelfConsistentMixing,
       SihvolaMixing,
       HanaiMixing,
       RayleighMixing,
       HomogeneousMedium,
       CoreShellMedium,
       LayeredMedium,
       RadialGradientMedium,
       SphericalInclusion,
       InclusionMedium,
       MeltingParticleMedium,
       TwoLayerMeltingSnowMedium,
       MultiPhaseMeltingSnowMedium,
       volume,
       surface_area,
       bounding_box,
       equivalent_radius,
       aspect_ratio,
       contains,
       surface_points,
       normal_vectors,
       radius_at,
       voxelize,
       voxel_permittivity,
       to_mesh,
       generate_koch_mesh,
       rescale,
       rotate,
       translate,
       epsilon,
       epsilon_at,
       mix,
       effective_permittivity,
       wiener_bounds,
       refractive_index_to_epsilon,
       epsilon_to_refractive_index,
       loss_tangent,
       complex_permittivity,
       export_obj,
       import_obj,
       read_lattice_shape,
       export_stl,
       export_vtk,
       to_transition_matrices,
       to_transition_matrices_shape,
       transition_matrix_input,
       DDADipoleModel,
       to_dda_dipoles,
       export_adda,
       export_ddscat,
       FDTDGrid,
       to_fdtd_grid,
       OpticalSurfaceMesh,
       to_igom_mesh,
       relative_error,
       mesh_volume_error,
       geometry_validation_table,
       rayleigh_sphere_benchmark,
       mixing_endpoint_validation,
       slice_labels,
       plot_particle,
       plot_voxels,
       plot_surface_mesh,
       plot_surface_mesh3d,
       plot_particle3d,
       plot_voxels3d,
       plot_dielectric

end
