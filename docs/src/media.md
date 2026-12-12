# Media

Media provide spatially varying permittivity through:

```julia
epsilon_at(medium, x, y, z, frequency, temperature)
```

The simplest implemented medium is `HomogeneousMedium`, where:

```math
\epsilon_r(x,y,z,f,T)=\epsilon_{\mathrm{material}}(f,T).
```

`voxelize(particle; dx, frequency, temperature)` evaluates this function on
occupied voxels and stores the result in `VoxelGrid.epsilon`.

Implemented media can be combined with any particle shape through
`Particle(shape, medium)`.

Implemented spatial media include:

- `HomogeneousMedium(material)`
- `CoreShellMedium(core, shell; core_radius)`
- `LayeredMedium(radii, materials)`
- `RadialGradientMedium(inner, outer; radius, power)`
- `InclusionMedium(background, inclusions)` with `SphericalInclusion`
- `MeltingParticleMedium` for uniform ice-water-air mixtures with an optional
  liquid-water shell
- `TwoLayerMeltingSnowMedium` for empirical ice-rich-core/water-rich-shell
  particles
- `MultiPhaseMeltingSnowMedium` for radial three-phase melting-snow profiles

For explicitly resolved ice-water voxels or a mass-conserving water shell, see
[mixed-phase precipitation](precipitation_models.md).

For the radial multiphase model, local volume fractions are interpolated as:

```math
f_j(r) = (1-s)f_{j,0} + s f_{j,1}, \qquad
s = \min\left[1, (r/R)^p\right].
```

```julia
shape = GaussianRandomSphere(1.0; sigma=0.18, seed=7)
medium = RadialGradientMedium(80.0 - 8.0im, 3.17 - 0.003im; radius=1.0)
particle = Particle(shape, medium)
grid = voxelize(particle; dx=0.16, frequency=10e9, temperature=263.15)
plot_voxels3d("medium_cutaway.svg", grid; cutaway=true)
```
