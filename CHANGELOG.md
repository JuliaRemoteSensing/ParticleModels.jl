# Changelog

## v0.1.0-alpha

- Added core particle, shape, medium, dielectric, and mixing interfaces.
- Added analytic shapes, random harmonic particles, Gaussian random spheres,
  rough spheroids, rough hexagonal prisms, Koch-like irregular particles,
  snow aggregates, melting snowflakes, pyramid stacks, bullet rosettes, sector
  snowflakes, dendrites, and Voronoi irregular aggregates.
- Added homogeneous, core-shell, layered, radial-gradient, inclusion, melting
  particle, two-layer melting-snow, and radial multiphase melting-snow media.
- Added Maxwell-Garnett, Bruggeman, Looyenga, BMA, EMA, Wiener bounds,
  Polder-van Santen, Sihvola, Hanai, Rayleigh, and self-consistent effective
  medium models.
- Added OBJ/STL/VTK mesh export, voxelization, SVG visualization, and shaded 3D
  renderings.
- Added dependency-light `to_transition_matrices` adapter and optional
  `TransitionMatrices.jl` package extension for supported analytic shapes.
- Added validation helpers and reproducible benchmark scripts for mesh-volume,
  Rayleigh-sphere, and effective-medium endpoint checks.
