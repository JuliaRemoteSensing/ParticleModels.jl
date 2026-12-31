# Changelog

All notable changes to this project are documented here. The format is based on
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Optional Basilisk CFD backend for transient axisymmetric raindrops, with a
  native, WSL, Docker or Podman runner and conversion of the final water shape
  to a particle for ADDA, FDTD and TransitionMatrices.jl preprocessing.
- Software and method citations for the optional CFD workflow in `CITATION.cff`
  and `CITATION.bib`.

## [0.1.1] - 2026-12-11

### Added

- **Faceted atmospheric crystal shapes (`src/geometry/cirrus_aerosols.jl`)**:
  `Bipyramid(sides, edge_length, half_height)` (regular `N`-gonal symmetric bipyramid, e.g., octahedron for `N = 4` and hexagonal bipyramid for `N = 6`) and `Droxtal(sides, edge_length, cap_edge_length, shaft_half_height, total_half_height)` (Yang et al. 2003 faceted ice droxtal) with `contains`, `volume`, `surface_area`, `bounding_box`, and `to_mesh`.
- **Wavefront `.obj` reader (`src/io/obj.jl`)**: `import_obj(path) -> SurfaceMesh`, supporting triangles, fan-triangulated `k`-gon faces, negative indices, `v/vt/vn` face tuples, and inline `#` comments.

### Changed

- Widened optional `TransitionMatrices` extension compatibility to `"0.8, 0.9"`.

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
  `UlabyElRayesVegetationPermittivity` (Ulaby & El-Rayes 1987), defaulting to
  the physics `e^{-iωt}` convention (`Im(ε) >= 0`, `Im(m) >= 0`, matching
  `TransitionMatrices.jl`, ADDA, DDSCAT, and IGOM) with optional
  `convention=:exp_plus_iwt`.
- **`TransitionMatrices.jl v0.8` package extension (`ext/ParticleModelsTransitionMatricesExt.jl`)**:
  - Passive `e^{-iωt}` refractive-index normalization (`Im(m) >= 0`, opt-out via `passive=false`).
  - Concrete conversions for `Sphere`, `Spheroid`, `Ellipsoid` (`SuperEllipsoid`),
    `Cylinder`, `HexagonalPrism` (`Prism`), `CoreShellMedium` (`CoreShellShape`),
    non-overlapping `SnowAggregate` (`ClusterShape`), and universal `ParticleModelShape`
    wrapper for arbitrary irregular snow crystals and inhomogeneous media via `IITM`.
  - Peer-like `recommend_solver(p::Particle, λ; ...)` and `transition_matrix(p::Particle, λ, slv; ...)` methods.
- **Ecosystem modeling modules (`src/distributions/`, `src/geometry/ensemble.jl`, `src/microphysics/`, `src/dielectrics/tables.jl`)**:
  - Orientation distributions: `AbstractOrientationDistribution`, `RandomOrientation`,
    `FixedOrientation`, `GaussianCantingOrientation`, `orientation_pdf`, `orientation_quadrature`.
  - Heterogeneous multi-particle / discrete random media container: `ParticleEnsemble`
    (with sphere-packing constructor, `minimum_gap`, `is_non_overlapping`, `volume_fraction`,
    and direct `TransitionMatrices.cluster_transition_matrix` / `cluster_scattering_properties` support).
  - Hydrometeor microphysics: `raindrop_axis_ratio` (Brandes 2002 / Thurai 2007 / Pruppacher–Beard 1970),
    `raindrop_particle`, `MassDiameterRelation` (`brown_francis_1995`, `hogan_2012`, `heymsfield_2010`),
    `particle_mass`, `effective_snow_density`, and `snow_particle`.
  - Optical/IR spectral table loaders: `parse_refractive_index_table` and `load_refractive_index_table`
    for Warren & Brandt (2008), `refractiveindex.info` CSV, and OPAC tables.
- **DDA, FDTD, and IGOM solver adapters (`src/adapters/`)**: `to_dda_dipoles`,
  `export_adda` (single- and multi-material `Nmat`), `export_ddscat`
  (`shape.dat`), `to_fdtd_grid` (`FDTDGrid` with `eps_real`, `eps_imag`, SI
  conductivity `sigma`, `material_ids`), and `to_igom_mesh` (`OpticalSurfaceMesh`
  with verified outward normals, areas, centroids, and divergence-theorem volume).
- **Extended particle geometries & size distributions (`src/geometry/`, `src/distributions/`)**:
  - `FractalAggregate` (Filippov, Zurita & Rosner 2000 sequential PCA non-overlapping soot/BC fractal aggregates, bridging directly to `TransitionMatrices.ClusterShape`), `radius_of_gyration`, `monomer_positions`.
  - `BeardChuangRaindrop` (Beard & Chuang 1987 / Chuang & Beard 1990 equilibrium raindrop) and `ConicalGraupel` (Wang 1982 / Olson et al. 2016).
  - `ChebyshevParticle`, `SuperSpheroid` (Lin & Bi 2018), `HexagonalBullet`, and `HollowHexagonalColumn` (Yang et al. 2013) with 1:1 `TransitionMatrices.jl` conversions.
  - `ExponentialPSD` (+ `marshall_palmer_psd`), `GammaPSD`, and `LogNormalPSD` with analytic `pdf`, `cdf`, `moment`, `mean_diameter`, `effective_radius`, `total_number`, and `size_quadrature`.
- **Core particle modeling library**: analytic, stochastic (`GaussianRandomSphere`,
  `RandomHarmonicParticle`, rough shapes), fractal (`KochIrregularParticle`),
  hydrometeor & snow-crystal geometries (`src/geometry/`); 11 effective-medium
  mixing rules (`src/mixing/`); homogeneous, core-shell, layered, radial-gradient,
  inclusion, and empirical melting-snow media (`src/media/`); voxelization,
  OBJ/STL/VTK export (`src/io/`), validation benchmarks (`src/validation/`), and
  standalone SVG visualization (`src/visualization/`).
- Full exported API docstring coverage (`checkdocs = :exports`), multi-OS CI with
  Codecov upload, and automated `Documenter.jl` deployment.
