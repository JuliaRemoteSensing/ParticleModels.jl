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

### CFD Raindrops (Optional)

With Basilisk `qcc` or a running Docker/Podman engine (Linux containers):

```julia
using ParticleModels

result = simulate_raindrop(4e-3; duration_s=0.02, output_dir="results")
p = raindrop_snapshot(result)
export_obj(joinpath(result.directory, "raindrop.obj"), p.shape)
```

The snapshot also works with the existing ADDA, FDTD and TransitionMatrices
adapters. See the [Basilisk guide](docs/src/basilisk.md) for setup on Windows,
macOS and Linux, WSL usage, and numerical limitations.

### Direct `TransitionMatrices.jl` Integration

When `TransitionMatrices.jl` (`≥ v0.8`) is loaded, the package extension
`ParticleModelsTransitionMatricesExt` activates automatically with zero core
dependency overhead:

```julia
using ParticleModels, TransitionMatrices

p   = Particle(ParticleModels.Spheroid(0.8, 0.5), HomogeneousMedium(water_permittivity()))
slv = recommend_solver(p, 2π; frequency=10e9, temperature=273.15)
𝐓   = transition_matrix(p, 2π, slv; frequency=10e9, temperature=273.15)

Cext = extinction_cross_section(𝐓, 2π)
Csca = scattering_cross_section(𝐓, 2π)
```

All built-in analytic shapes (`Sphere`, `Spheroid`, `Ellipsoid`, `Cylinder`,
`HexagonalPrism`, `ChebyshevParticle`, `SuperSpheroid`, `HexagonalBullet`),
`CoreShellMedium`, `FractalAggregate`, `ParticleEnsemble` (`cluster_transition_matrix`,
`cluster_scattering_properties`), and arbitrary irregular or inhomogeneous models
(`BulletRosette`, `BeardChuangRaindrop`, `DendriteSnowflake`, `MeltingSnowflake`,
`RadialGradientMedium`, etc.) convert directly to `TransitionMatrices.AbstractShape`
with passive ``e^{-i\omega t}`` refractive-index normalization (``\operatorname{Im}(m) \ge 0``).

## Features

- **Particle Geometries (`src/geometry/`)**:
  - Analytic & aerosol shapes: `Sphere`, `Spheroid`, `Ellipsoid`, `Cylinder`, `HexagonalPrism`, `ChebyshevParticle`, `SuperSpheroid`, `HexagonalBullet`, `HollowHexagonalColumn`
  - Precipitation hydrometeors: `BeardChuangRaindrop` (equilibrium flat-bottom raindrop), `ConicalGraupel`
  - Stochastic & fractal shapes: `GaussianRandomSphere`, `RandomHarmonicParticle`, `RoughSpheroid`, `RoughHexagonalPrism`, `KochIrregularParticle`, `FractalAggregate` (Filippov et al. 2000 non-overlapping soot/BC fractal aggregates)
  - Snow crystals & polyhedra: `SnowAggregate`, `MeltingSnowflake`, `SquarePyramid`, `PyramidStackParticle`, `BulletRosette`, `SectorSnowflake`, `DendriteSnowflake`, `VoronoiIrregularAggregate`
  - Rigid transforms (`rescale`, `rotate`, `translate`), `ParticleEnsemble` heterogeneous clusters & discrete random media (`minimum_gap`, `is_non_overlapping`, `volume_fraction`), surface sampling, triangulation (`to_mesh`), and 3D `VoxelGrid` voxelization
- **Size & Orientation Distributions (`src/distributions/`)**:
  - `ExponentialPSD` (+ `marshall_palmer_psd`), `GammaPSD`, `LogNormalPSD` with analytic `pdf`, `cdf`, `moment`, `mean_diameter`, `effective_radius`, `total_number`, and `size_quadrature`
  - `RandomOrientation`, `FixedOrientation`, `GaussianCantingOrientation` (`orientation_pdf`, `orientation_quadrature`, callable directly as `dist(α, β, γ)`)
- **Hydrometeor Microphysics (`src/microphysics/`)**:
  - `raindrop_axis_ratio` (Brandes 2002, Thurai 2007, Pruppacher & Beard 1970) & `raindrop_particle`
  - `MassDiameterRelation` (`brown_francis_1995`, `hogan_2012`, `heymsfield_2010`), `particle_mass`, `effective_snow_density`, & `snow_particle`
- **Physical Dielectrics (`src/dielectrics/`)**:
  - Analytical dispersion & tables: `ConstantPermittivity`, `AirPermittivity`, `SingleDebyeModel`, `DoubleDebyeModel`, `ColeColeModel`, `HavriliakNegamiModel`, `DrudeModel`, `LorentzModel`, `DrudeLorentzModel`, `TabulatedPermittivity`, `parse_refractive_index_table`, `load_refractive_index_table`
  - Water & ocean: `WaterPermittivity` (Liebe, Hufford & Manabe 1991 / ITU-R P.840-7), `MeissnerWentzWaterPermittivity` (Meissner & Wentz 2004/2012 pure & saline seawater), `TurnerKneifelCadedduWaterPermittivity` (TKC 2016 supercooled cloud water)
  - Ice & snow: `IcePermittivity` (Mätzler 2006 / ITU-R P.527-6), `HuffordIcePermittivity` (Hufford 1991 / 1 THz), `SnowPermittivity` (dry & wet snow)
  - Land: `DobsonSoilPermittivity` (Dobson 1985 / Peplinski 1995), `UlabyElRayesVegetationPermittivity` (Ulaby & El-Rayes 1987)
- **Effective-Medium Mixing Rules (`src/mixing/`)**:
  - Maxwell Garnett, Bruggeman, Looyenga, BMA, EMA, Wiener bounds, Polder–van Santen, Sihvola, Hanai, Rayleigh, and self-consistent ellipsoidal mixing
- **Spatial Media (`src/media/`)**:
  - `HomogeneousMedium`, `CoreShellMedium`, `LayeredMedium`, `RadialGradientMedium`, `InclusionMedium`, `MeltingParticleMedium`, `TwoLayerMeltingSnowMedium`, `MultiPhaseMeltingSnowMedium`
- **Solver Adapters, Export, Validation & Visualization (`src/adapters/`, `src/io/`, `src/validation/`, `src/visualization/`)**:
  - Optional `TransitionMatrices.jl v0.8` extension (`to_transition_matrices_shape`, `recommend_solver`, `transition_matrix`)
  - DDA exporters (`to_dda_dipoles`, `export_adda`, `export_ddscat`), FDTD structured grid (`to_fdtd_grid`), and outward-oriented IGOM optical surface mesh (`to_igom_mesh`)
  - OBJ, STL, and VTK mesh export; standalone SVG 2D/3D particle, voxel, mesh, and dielectric-curve rendering; mesh-volume, Rayleigh-sphere, and effective-medium endpoint validation helpers.

## References

For software citations, see [`CITATION.cff`](CITATION.cff) and
[`CITATION.bib`](CITATION.bib). When using the CFD raindrop workflow, also cite
[Basilisk](https://basilisk.fr/) and [Popinet (2009)](https://doi.org/10.1016/j.jcp.2009.04.042)
for the adaptive VOF method; cite [Popinet (2018)](https://doi.org/10.1146/annurev-fluid-122316-045034)
for the surface-tension methods. Record the Basilisk source revision or archive
hash used in the simulation.

- H. J. Liebe, G. A. Hufford & T. Manabe, *A model for the complex permittivity of water at frequencies below 1 THz*, Int. J. Infrared Millimeter Waves **12**(7), 659–675 (1991), [doi:10.1007/BF01008897](https://doi.org/10.1007/BF01008897).
- G. Hufford, *A model for the complex permittivity of ice at frequencies below 1 THz*, Int. J. Infrared Millimeter Waves **12**(7), 677–682 (1991), [doi:10.1007/BF01008898](https://doi.org/10.1007/BF01008898).
- T. Meissner & F. J. Wentz, *The complex dielectric constant of pure and sea water from microwave satellite observations*, IEEE Trans. Geosci. Remote Sens. **42**(9), 1836–1849 (2004), [doi:10.1109/TGRS.2004.831888](https://doi.org/10.1109/TGRS.2004.831888); and **50**(8), 3004–3026 (2012).
- D. D. Turner, S. Kneifel & M. P. Cadeddu, *An improved liquid water absorption model at microwave frequencies for supercooled liquid water clouds*, J. Atmos. Oceanic Technol. **33**(1), 33–44 (2016), [doi:10.1175/JTECH-D-15-0074.1](https://doi.org/10.1175/JTECH-D-15-0074.1).
- C. Mätzler, *Thermal Microwave Radiation: Applications for Remote Sensing*, Chapter 5: Microwave dielectric properties of ice, IET Electromagnetic Waves Series **52**, 456–460 (2006).
- M. C. Dobson, F. T. Ulaby, M. T. Hallikainen & M. A. El-Rayes, *Microwave dielectric behavior of wet soil — Part II: Dielectric mixing models*, IEEE Trans. Geosci. Remote Sens. **GE-23**(1), 35–46 (1985), [doi:10.1109/TGRS.1985.289498](https://doi.org/10.1109/TGRS.1985.289498); N. R. Peplinski, F. T. Ulaby & M. C. Dobson, **33**(3), 803–807 (1995).
- F. T. Ulaby & M. A. El-Rayes, *Microwave dielectric spectrum of vegetation — Part II: Dual-dispersion model*, IEEE Trans. Geosci. Remote Sens. **GE-25**(5), 550–557 (1987), [doi:10.1109/TGRS.1987.289833](https://doi.org/10.1109/TGRS.1987.289833).
- Y. Xiong & Z. Wu, *TransitionMatrices.jl*, Comput. Phys. Commun. 110439 (2026), [doi:10.1016/j.cpc.2026.110439](https://doi.org/10.1016/j.cpc.2026.110439).
