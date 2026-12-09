# ParticleModels.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaRemoteSensing.github.io/ParticleModels.jl/dev/)
[![CI](https://github.com/JuliaRemoteSensing/ParticleModels.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/JuliaRemoteSensing/ParticleModels.jl/actions/workflows/CI.yml)
[![Coverage](https://codecov.io/gh/JuliaRemoteSensing/ParticleModels.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaRemoteSensing/ParticleModels.jl)

`ParticleModels.jl` is a zero-core-dependency Julia geometry, dielectric, and
effective-medium modeling toolkit for electromagnetic scattering simulations of
hydrometeors, snow crystals, aerosols, and irregular particles. It composes
natively with [`TransitionMatrices.jl`](https://github.com/JuliaRemoteSensing/TransitionMatrices.jl)
via an optional package extension, and exports meshes and voxel grids for DDA,
FDTD, and geometrical-optics workflows.

## Installation

`ParticleModels.jl` requires Julia ≥ 1.10:

```julia-repl
pkg> add ParticleModels
```

## Quick Start

```julia
using ParticleModels

# Hydrometeor geometry + physical microwave dielectric model
shape  = Spheroid(1.0e-3, 0.6e-3)
medium = HomogeneousMedium(water_permittivity())
p      = Particle(shape, medium)

# Evaluate complex permittivity at 10 GHz, 273.15 K and voxelize
eps  = epsilon_at(p.medium, 0.0, 0.0, 0.0, 10e9, 273.15)
grid = voxelize(p; dx=0.1e-3, frequency=10e9, temperature=273.15)
```

### Direct `TransitionMatrices.jl` Integration

When `TransitionMatrices.jl` (`≥ v0.8`) is loaded, the package extension
`ParticleModelsTransitionMatricesExt` activates automatically with zero core
dependency overhead:

```julia
using ParticleModels, TransitionMatrices

p   = Particle(Spheroid(0.8, 0.5), HomogeneousMedium(water_permittivity()))
slv = recommend_solver(p, 2π; frequency=10e9, temperature=273.15)
𝐓   = transition_matrix(p, 2π, slv; frequency=10e9, temperature=273.15)

Cext = extinction_cross_section(𝐓, 2π)
Csca = scattering_cross_section(𝐓, 2π)
```

All built-in analytic shapes (`Sphere`, `Spheroid`, `Ellipsoid`, `Cylinder`,
`HexagonalPrism`), `CoreShellMedium`, non-overlapping `SnowAggregate`, and
arbitrary irregular or inhomogeneous models (`BulletRosette`, `DendriteSnowflake`,
`MeltingSnowflake`, `RadialGradientMedium`, etc.) convert directly to
`TransitionMatrices.AbstractShape` with passive ``e^{-i\omega t}`` refractive
index normalization (``\operatorname{Im}(m) \ge 0``).

## Features

- **Particle Geometries (`src/geometry/`)**:
  - Analytic shapes: `Sphere`, `Spheroid`, `Ellipsoid`, `Cylinder`, `HexagonalPrism`
  - Stochastic & fractal shapes: `GaussianRandomSphere`, `RandomHarmonicParticle`, `RoughSpheroid`, `RoughHexagonalPrism`, `KochIrregularParticle`
  - Hydrometeors & polyhedra: `SnowAggregate`, `MeltingSnowflake`, `SquarePyramid`, `PyramidStackParticle`, `BulletRosette`, `SectorSnowflake`, `DendriteSnowflake`, `VoronoiIrregularAggregate`
  - Rigid transforms (`rescale`, `rotate`, `translate`), surface sampling, triangulation (`to_mesh`), and 3D `VoxelGrid` voxelization
- **Physical Dielectrics (`src/dielectrics/`)**:
  - `ConstantPermittivity`, `AirPermittivity`, `SingleDebyeModel`, `DoubleDebyeModel`
  - `WaterPermittivity` (Liebe, Hufford & Manabe 1991 / ITU-R P.840-7 double-Debye liquid water)
  - `IcePermittivity` (Mätzler 2006 / ITU-R P.527-6 pure microwave ice)
  - `SnowPermittivity` (density- and liquid-water-dependent dry/wet snow)
- **Effective-Medium Mixing Rules (`src/mixing/`)**:
  - Maxwell Garnett, Bruggeman, Looyenga, BMA, EMA, Wiener bounds, Polder–van Santen, Sihvola, Hanai, Rayleigh, and self-consistent ellipsoidal mixing
- **Spatial Media (`src/media/`)**:
  - `HomogeneousMedium`, `CoreShellMedium`, `LayeredMedium`, `RadialGradientMedium`, `InclusionMedium`, `MeltingParticleMedium`, `TwoLayerMeltingSnowMedium`, `MultiPhaseMeltingSnowMedium`
- **Export, Validation & Visualization (`src/io/`, `src/validation/`, `src/visualization/`)**:
  - OBJ, STL, and VTK mesh export; standalone SVG 2D/3D particle, voxel, mesh, and dielectric-curve rendering; mesh-volume, Rayleigh-sphere, and effective-medium endpoint validation helpers.

## References

- H. J. Liebe, G. A. Hufford & T. Manabe, *A model for the complex permittivity of water at frequencies below 1 THz*, Int. J. Infrared Millimeter Waves **12**(7), 659–675 (1991), [doi:10.1007/BF01008897](https://doi.org/10.1007/BF01008897).
- C. Mätzler, *Thermal Microwave Radiation: Applications for Remote Sensing*, Chapter 5: Microwave dielectric properties of ice, IET Electromagnetic Waves Series **52**, 456–460 (2006).
- Y. Xiong & Z. Wu, *TransitionMatrices.jl*, Comput. Phys. Commun. 110439 (2026), [doi:10.1016/j.cpc.2026.110439](https://doi.org/10.1016/j.cpc.2026.110439).
