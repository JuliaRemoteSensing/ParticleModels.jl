# Resolved mixed-phase precipitation

The models below generate particle geometry and material fields for scattering
experiments. They take a prescribed melt or rime amount as input.

## Source programs and data

| Resource | Available material and use here |
|---|---|
| [Leinonen's aggregation](https://github.com/jleinonen/aggregation) | MIT-licensed Python tool for ice-crystal aggregation and riming. Its uncompressed three-column integer `Aggregate.grid()` output can be read by `read_lattice_shape`. |
| [snowScatt](https://github.com/OPTIMICe-team/snowScatt) and [its paper](https://doi.org/10.5194/gmd-14-1511-2021) | GPL-3.0 Python scattering and microphysics toolkit. Useful for comparing aggregate statistics and scattering, with no code incorporated here. |
| [NASA OpenSSP](https://storm.pps.eosdis.nasa.gov/storm/OpenSSP.jsp) and [SnowMeLT](https://doi.org/10.1175/JAS-D-22-0150.1) | Snow particle database and a thermal/fluid SPH melting model. The paper describes the dry geometries available from OpenSSP and melt simulations available from the authors upon request. Convert any obtained geometry to the documented lattice layout before importing. |
| [HAILMELT](https://github.com/hvagasky/HAILMELT_2024manuscript) and [its paper](https://doi.org/10.1175/MWR-D-24-0180.1) | Research code for the falling-hail melting and sensitivity study. The model below uses prescribed melt mass fractions and a spherical scattering geometry. |
| [SnowflakeToolkit](https://github.com/milasudril/snowflake-toolkit) | C++ toolkit for crystal and aggregate geometries. Its README directs readers to component-specific licenses. |

The Julia implementations below are independent. No third-party code or
particle data is bundled.

## Surface-first lattice melting

[Ori et al. (2014), Sect. 2.2, Eq. (5)](https://doi.org/10.1002/2014JD021616)
select an ice cell using the phases of its six face neighbours. For the
current set of ice cells, use

```math
w_i = n_{\mathrm{air}}(i) + 0.1 n_{\mathrm{water}}(i),\qquad
\Pr(i\text{ melts})=\frac{w_i}{\sum_{j\in\mathrm{ice}}w_j}.
```

After each conversion, update the neighbouring ice weights. The requested
`melt_fraction` is **occupied lattice volume fraction**, rounded to the
nearest cell, so the bound on volume fraction error is `0.5 / N`. For a fixed
seed, later states contain every cell melted in earlier states. This fixed
support morphology preserves occupied volume. It has no density correction,
water motion, or change in shape, so it is best used for small melt fractions
or controlled comparisons of spatial distributions.

## Directional snow riming

[Leinonen and Szyrmer (2015)](https://doi.org/10.1002/2015EA000102) use
particle growth by aggregation and rime accretion. Our lattice variant is a
single-direction, zero-penetration comparison case. For a chosen axis, select
an occupied projected column uniformly and add one cell on its incoming
side, immediately adjacent to the current outermost cell. For `N_r` added
cells with the same density as the original ice,

```math
V_r=N_r\,\Delta^3,\qquad f_r=\frac{N_r}{N_0+N_r}.
```

The directional model keeps the projected footprint fixed. The full published
generator also allows tumbling, penetration and compaction. Use the source
program when those processes are required.

## Water-coated hail

[Ryzhkov et al. (2011)](https://doi.org/10.1175/2010JAMC2363.1) compare
uniform and two-layer descriptions of melting hail for polarimetric radar.
[Ryzhkov et al. (2013)](https://doi.org/10.1175/JAMC-D-13-073.1) study its
spectral microphysics. For a spherical analogue with dry radius `R0` and
liquid-water **mass fraction** `f`, retain all water as a concentric shell:

```math
R_{\mathrm{ice}}=R_0(1-f)^{1/3},\qquad
R_{\mathrm{out}}=R_0\left(1-f+f\frac{\rho_i}{\rho_w}\right)^{1/3}.
```

Then `rho_i * V_ice + rho_w * V_water` equals the initial ice mass.
The geometry omits shedding, porosity, asymmetric water pooling and
heat transfer. The fully dry and fully liquid limits are homogeneous spheres.

## Julia and solver interfaces

```julia
using ParticleModels

dry = DendriteSnowflake(1.5e-3; core_radius=0.27e-3, thickness=0.24e-3)
wet = lattice_melt_particle(dry; dx=0.06e-3, melt_fraction=0.10, seed=7)
rimed = rimed_snow_particle(dry; dx=0.06e-3, rime_voxels=300, seed=7)
hail = melting_hail_particle(3e-3; melt_fraction=0.20)

# For a decompressed aggregation grid (integer x y z; use its grid_res):
# dry = read_lattice_shape("aggregate.txt"; dx=40e-6)
export_adda("wet_snow.geom", wet; dx=0.06e-3, frequency=10e9, temperature=273.15)
fdtd = to_fdtd_grid(wet; dx=0.06e-3, frequency=10e9, temperature=273.15)
```

With `TransitionMatrices` loaded, `to_transition_matrices_shape` exposes the
spatial field of lattice particles to IITM and maps the partially melted
spherical hail to a native core-shell shape. The dependency-light
`to_transition_matrices` reports only a center-material approximation.
Check the IITM radial and angular resolution against the voxel size, and
use the same native grid spacing for ADDA and FDTD when comparing fields.
