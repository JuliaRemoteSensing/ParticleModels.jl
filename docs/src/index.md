# ParticleModels.jl

ParticleModels.jl is a geometry and dielectric modeling toolkit for
electromagnetic scattering simulations of hydrometeors and irregular
particles.

The current v0.1-alpha feature set provides:

- `Particle`, `AbstractParticleShape`, `AbstractMediumModel`,
  `AbstractDielectricModel`, and `AbstractMixingModel`.
- Analytic `Sphere`, `Spheroid`, `Ellipsoid`, `Cylinder`, and
  `HexagonalPrism` shapes.
- Random, rough, fractal, snow-aggregate, bullet-rosette, dendrite, sector
  plate, pyramid-stack, and Voronoi-aggregate shapes.
- `ConstantPermittivity`, spatial media, melting-snow media, and effective
  medium mixing models.
- `voxelize(shape)` and `voxelize(particle)` returning `VoxelGrid`.
- Lightweight `to_transition_matrices` named-tuple export without requiring
  TransitionMatrices.jl as a hard dependency.

```julia
using ParticleModels

shape = Spheroid(1.0e-3, 0.6e-3)
medium = HomogeneousMedium(3.0 - 0.1im)
particle = Particle(shape, medium)
grid = voxelize(particle; dx=0.1e-3, frequency=10e9, temperature=273.15)
```
