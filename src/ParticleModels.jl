module ParticleModels

import Base: contains

abstract type AbstractParticleShape end
abstract type AbstractMediumModel end
abstract type AbstractDielectricModel end
abstract type AbstractMixingModel end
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

include("geometry/GeometryBase.jl")
include("geometry/SurfaceSampling.jl")
include("geometry/AnalyticShapes.jl")
include("geometry/RandomShapes.jl")
include("geometry/FractalShapes.jl")
include("geometry/HydrometeorShapes.jl")
include("geometry/SnowCrystalShapes.jl")
include("dielectrics/DielectricBase.jl")
include("dielectrics/MaterialLibrary.jl")
include("media/MediumBase.jl")
include("mixing/MixingBase.jl")
include("mixing/MaxwellGarnett.jl")
include("mixing/Bruggeman.jl")
include("mixing/Looyenga.jl")
include("mixing/BMA.jl")
include("mixing/EMA.jl")
include("mixing/WienerBounds.jl")
include("mixing/AdvancedEffectiveMedia.jl")
include("media/HomogeneousMedium.jl")
include("media/CoreShellMedium.jl")
include("media/LayeredMedium.jl")
include("media/RadialGradientMedium.jl")
include("media/InclusionMedium.jl")
include("media/MeltingParticleMedium.jl")
include("media/MeltingSnowEmpiricalMedia.jl")
include("geometry/Voxelization.jl")
include("io/ExportOBJ.jl")
include("io/ExportSTL.jl")
include("io/ExportVTK.jl")
include("adapters/TransitionMatricesAdapter.jl")
include("validation/ValidationBase.jl")
include("visualization/PlotParticles.jl")

export AbstractParticleShape,
       AbstractMediumModel,
       AbstractDielectricModel,
       AbstractMixingModel,
       AbstractParticle,
       Particle,
       SurfaceMesh,
       VoxelGrid,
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
       ConstantPermittivity,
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
       export_stl,
       export_vtk,
       to_transition_matrices,
       to_transition_matrices_shape,
       transition_matrix_input,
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
