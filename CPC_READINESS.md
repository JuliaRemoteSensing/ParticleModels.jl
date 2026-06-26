# CPC Readiness Checklist

ParticleModels.jl is being prepared as a CPC-style scientific software
package. This checklist tracks the evidence needed before submission.

## Implemented

- Standard Julia package layout with tests, examples, documentation, CI, MIT
  license, and citation metadata.
- Broad catalog of particle shapes, dielectric media, and effective-medium
  mixing rules.
- Mesh, voxel, OBJ/STL/VTK export, SVG plots, and shaded 3D particle figures.
- Dependency-light `to_transition_matrices` adapter.
- Optional `ParticleModelsTransitionMatricesExt` extension for concrete
  `TransitionMatrices.jl` shape conversion for spheres, spheroids, cylinders,
  and hexagonal prisms.
- Deterministic validation API:
  - mesh-volume error checks;
  - Rayleigh-limit homogeneous-sphere benchmark;
  - effective-medium endpoint checks.
- Reproducible validation script:
  `julia --project=. benchmark/run_validation.jl`.

## Required Before CPC Submission

- Add full manuscript-quality benchmark suite:
  - Mie/TransitionMatrices comparison for homogeneous spheres;
  - spheroid/cylinder/prism comparison against TransitionMatrices.jl;
  - resolution convergence for random, dendritic, aggregate, and Voronoi shapes;
  - effective-medium numerical comparisons against published values.
- Expand optional TransitionMatrices integration:
  - direct transition-matrix workflow examples;
  - arbitrary-shape/IITM bridge for mesh-based particles if supported by the
    upstream shape interface.
- Add automated documentation deployment and badge links.
- Create final CPC Program Summary:
  - program title;
  - licensing;
  - programming language;
  - nature of problem;
  - solution method;
  - restrictions;
  - additional comments;
  - running time examples.
- Archive a release artifact on Zenodo or Mendeley Data and add DOI to
  `CITATION.cff`.
- Freeze all manuscript figures and tables with scripts under `paper/` or
  `benchmark/`.

## Current Submission Assessment

The package is now a credible CPC prototype, but it should be treated as
pre-submission software until the external solver comparisons and
manuscript-grade validation tables are complete.
