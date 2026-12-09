# Changelog

All notable changes to this project are documented here. The format is based on
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-09

### Added

- **Physical dielectric models (`src/dielectrics/`)**: `AirPermittivity`,
  `SingleDebyeModel`, `DoubleDebyeModel`, `ColeColeModel`, `HavriliakNegamiModel`,
  `DrudeModel`, `LorentzModel`, `DrudeLorentzModel`, `TabulatedPermittivity`,
  `WaterPermittivity` (Liebe, Hufford & Manabe 1991 / ITU-R P.840-7),
  `MeissnerWentzWaterPermittivity` (Meissner & Wentz 2004/2012 pure & saline seawater),
  `TurnerKneifelCadedduWaterPermittivity` (TKC 2016 supercooled cloud water),
  `IcePermittivity` (Mätzler 2006 / ITU-R P.527-6), `HuffordIcePermittivity`
  (Hufford 1991 / 1 THz), `SnowPermittivity` (dry & wet snow),
  `DobsonSoilPermittivity` (Dobson 1985 / Peplinski 1995), and
  `UlabyElRayesVegetationPermittivity` (Ulaby & El-Rayes 1987), all supporting
  explicit `:exp_plus_iwt` / `:exp_minus_iwt` time-harmonic conventions.
- **`TransitionMatrices.jl v0.8` package extension (`ext/ParticleModelsTransitionMatricesExt.jl`)**:
  - Passive `e^{-iωt}` refractive-index normalization (`Im(m) >= 0`, opt-out via `passive=false`).
  - Concrete conversions for `Sphere`, `Spheroid`, `Ellipsoid` (`SuperEllipsoid`),
    `Cylinder`, `HexagonalPrism` (`Prism`), `CoreShellMedium` (`CoreShellShape`),
    non-overlapping `SnowAggregate` (`ClusterShape`), and universal `ParticleModelShape`
    wrapper for arbitrary irregular snow crystals and inhomogeneous media via `IITM`.
  - Peer-like `recommend_solver(p::Particle, λ; ...)` and `transition_matrix(p::Particle, λ, slv; ...)` methods.
- **Core particle modeling library**: analytic, stochastic (`GaussianRandomSphere`,
  `RandomHarmonicParticle`, rough shapes), fractal (`KochIrregularParticle`),
  hydrometeor & snow-crystal geometries (`src/geometry/`); 11 effective-medium
  mixing rules (`src/mixing/`); homogeneous, core-shell, layered, radial-gradient,
  inclusion, and empirical melting-snow media (`src/media/`); voxelization,
  OBJ/STL/VTK export (`src/io/`), validation benchmarks (`src/validation/`), and
  standalone SVG visualization (`src/visualization/`).
- Full exported API docstring coverage (`checkdocs = :exports`), multi-OS CI with
  Codecov upload, and automated `Documenter.jl` deployment.
