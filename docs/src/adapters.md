# Adapters

`to_transition_matrices(particle; frequency, temperature)` returns a
dependency-light named tuple:

```julia
(shape=(kind=:spheroid, a=..., c=...), epsilon=..., refractive_index=...)
```

This keeps the core package loadable without `TransitionMatrices.jl` installed.

## Optional `TransitionMatrices.jl` Extension

When `TransitionMatrices.jl` is loaded, the package extension
`ParticleModelsTransitionMatricesExt` activates automatically so the two
packages compose like peers without any hard core dependency:

```julia
using ParticleModels, TransitionMatrices

p = Particle(Spheroid(0.8, 0.5), HomogeneousMedium(3.0 - 0.1im))
tm_shape = to_transition_matrices_shape(p; frequency=10e9, temperature=273.15)
slv = recommend_solver(p, 2π; frequency=10e9, temperature=273.15)
𝐓 = transition_matrix(p, 2π, slv; frequency=10e9, temperature=273.15)
```

### Time-Harmonic Sign Convention

`TransitionMatrices.jl` follows Mishchenko's ``e^{-i\omega t}`` convention,
where passive absorbing media have ``\operatorname{Im}(m) \ge 0``. Because
engineering dielectric models in `ParticleModels.jl` often express passive
losses with ``\operatorname{Im}(\varepsilon) \le 0``,
`to_transition_matrices_shape` normalizes passive refractive indices to
`complex(real(m), abs(imag(m)))` by default (pass `passive=false` to preserve
the raw branch).

### Supported Shape & Medium Conversions

- Homogeneous analytic shapes:
  - `Sphere` -> `TransitionMatrices.Spheroid(r, r, m)`
  - `Spheroid` -> `TransitionMatrices.Spheroid(a, c, m)`
  - `Ellipsoid` -> `TransitionMatrices.SuperEllipsoid(a, b, c, 2.0, 2.0, m)`
  - `Cylinder` -> `TransitionMatrices.Cylinder(r, h, m)`
  - `HexagonalPrism` -> `TransitionMatrices.Prism(6, basal_radius, h, m)`
  - `ChebyshevParticle` -> `TransitionMatrices.Chebyshev(r0, epsilon, n, m)`
  - `SuperSpheroid` -> `TransitionMatrices.SuperSpheroid(a, c, n, m)`
  - `HexagonalBullet` -> `TransitionMatrices.Bullet(6, basal_radius, column_length, tip_length, m)`
- Multi-interface & cluster models (`TransitionMatrices.jl >= 0.8`):
  - `Sphere` / `Spheroid` with `CoreShellMedium` -> `TransitionMatrices.CoreShellShape`
  - `FractalAggregate` & non-overlapping homogeneous `SnowAggregate` -> `TransitionMatrices.ClusterShape`
- Universal fallback for all other shapes and inhomogeneous media
  (`GaussianRandomSphere`, `BulletRosette`, `DendriteSnowflake`,
  `MeltingSnowflake`, `RadialGradientMedium`, `LayeredMedium`,
  `InclusionMedium`, overlapping aggregates, etc.):
  - Wrapped in `ParticleModelShape <: TransitionMatrices.AbstractShape{Float64, ComplexF64}`
    delegating `refractive_index(s, x)` to `contains` + `epsilon_at`, directly
    solvable with `TransitionMatrices.IITM`.
