# Geometry

All shapes implement:

```julia
volume(shape)
surface_area(shape)
bounding_box(shape)
equivalent_radius(shape)
aspect_ratio(shape)
contains(shape, x, y, z)
surface_points(shape; ntheta=32, nphi=64)
normal_vectors(shape; ntheta=32, nphi=64)
voxelize(shape; dx, padding=0.0)
to_mesh(shape; resolution=:medium)
```

Milestone 1 analytic volume formulas are:

```math
V_{\mathrm{sphere}} = \frac{4}{3}\pi r^3
```

```math
V_{\mathrm{spheroid}} = \frac{4}{3}\pi a^2 c
```

```math
V_{\mathrm{ellipsoid}} = \frac{4}{3}\pi abc
```

```math
V_{\mathrm{cylinder}} = \pi r^2 h
```

```math
V_{\mathrm{hex}} = \frac{3\sqrt{3}}{2}R^2h
```

`rescale`, `rotate`, and `translate` return wrapper shapes so the original
analytic shape remains available for solver adapters.

## Koch Irregular Particle

`KochIrregularParticle` is a Macke-like irregular particle generator. It starts
from a regular tetrahedron and recursively raises the central sub-triangle of
each face along the outward normal. Generation 0 has four triangular faces; each
generation multiplies the face count by six.

```julia
shape = KochIrregularParticle(1.0; generation=3, displacement_ratio=0.28)
mesh = generate_koch_mesh(shape)
plot_particle3d("koch.svg", shape)
```

## Gaussian Random Sphere

`GaussianRandomSphere` implements a reproducible lognormal star-shaped random
sphere using a real spherical-harmonic expansion:

```julia
shape = GaussianRandomSphere(1.0; sigma=0.15, correlation_angle=pi/6,
    lmax=12, seed=2024, normalize_volume=true)
plot_particle3d("grs.svg", shape)
```

The parameters control mean radius, roughness, angular correlation length,
spherical-harmonic truncation, reproducible seed, and volume normalization.

## Random And Hydrometeor Shapes

Additional implemented shapes:

- `RandomHarmonicParticle`: generic star-shaped spherical-harmonic particle.
- `RoughSpheroid`: spheroid multiplied by correlated radial roughness.
- `RoughHexagonalPrism`: hexagonal-prism ray geometry multiplied by correlated
  roughness.
- `SnowAggregate`: reproducible random aggregate of small prism/spheroid/sphere
  monomers.
- `MeltingSnowflake`: geometry wrapper for melting aggregate workflows.
- `Bipyramid`: regular `N`-gonal symmetric bipyramid (e.g., octahedron for `N = 4`,
  hexagonal bipyramid for `N = 6`) with tight `bounding_box` and closed oriented `to_mesh`.
- `Droxtal`: Yang et al. (2003) faceted `N`-fold ice droxtal (`shaft_half_height >= 0`,
  with watertight 3-ring manifold closure at `shaft_half_height == 0`).

## Snow-Crystal And Polyhedral Shapes

Additional three-dimensional particle models are implemented as closed meshes
or finite-thickness plates:

- `SquarePyramid`: single square pyramid with analytic volume and surface area.
- `PyramidStackParticle`: reproducible stack of square pyramids for irregular
  polyhedral ice-particle experiments.
- `BulletRosette`: hexagonal bullet arms with pyramidal caps radiating from a
  common center.
- `SectorSnowflake`: six-fold finite-thickness sector plate.
- `DendriteSnowflake`: six-fold finite-thickness dendritic plate with main arms
  and side branches.
- `VoronoiIrregularAggregate`: bounded aggregate of convex Voronoi cells carved
  by external shell seeds.

All of these shapes support `to_mesh`, `contains`, `bounding_box`,
`surface_points`, `plot_particle3d`, mesh export, voxelization through the
generic shape interface, and `to_transition_matrices`.
