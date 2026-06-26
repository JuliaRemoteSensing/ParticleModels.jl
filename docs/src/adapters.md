# Adapters

`to_transition_matrices(particle; frequency, temperature)` returns a
dependency-light named tuple:

```julia
(shape=(kind=:spheroid, a=..., c=...), epsilon=..., refractive_index=...)
```

This keeps the core package loadable without TransitionMatrices.jl installed.

## Optional TransitionMatrices.jl Extension

When `TransitionMatrices.jl` is loaded, the package extension
`ParticleModelsTransitionMatricesExt` enables:

```julia
using ParticleModels, TransitionMatrices

p = Particle(Spheroid(1.0, 0.6), HomogeneousMedium(3.0 - 0.1im))
tm_shape = to_transition_matrices_shape(p; frequency=10e9, temperature=273.15)
input = transition_matrix_input(p; frequency=10e9, temperature=273.15)
```

Currently supported concrete conversions are:

- `Sphere` -> `TransitionMatrices.Spheroid(r, r, m)`
- `Spheroid` -> `TransitionMatrices.Spheroid(a, c, m)`
- `Cylinder` -> `TransitionMatrices.Cylinder(r, h, m)`
- `HexagonalPrism` -> `TransitionMatrices.Prism(6, side, h, m)`

More complex random, aggregate, dendritic, and Voronoi shapes continue to return
mesh-rich named tuples through `to_transition_matrices`; these are intended for
future IITM/arbitrary-shape extension work.
