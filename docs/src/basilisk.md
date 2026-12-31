# CFD Raindrops With Basilisk

[`simulate_raindrop`](@ref) runs [Basilisk C](https://basilisk.fr/), an optional
external CFD solver. Installing or loading `ParticleModels.jl` does not install
or start it. For an empirical equilibrium drop without a CFD runtime, use
[`raindrop_particle`](@ref) instead.

## Setup

| Host | Backend | Requirement |
| :--- | :--- | :--- |
| Linux | `:native`, `:docker`, `:podman` | [Basilisk `qcc`](https://basilisk.fr/src/INSTALL) and a C toolchain, or a running container engine |
| macOS | `:native`, `:docker`, `:podman` | Local `qcc` and a C toolchain, or a running Linux container VM |
| Windows | `:docker`, `:podman`, `:wsl` | A running Linux container engine, or WSL with `qcc` installed in the selected distro |

The default `backend=:auto` checks native `qcc` on Unix, then Docker and Podman,
then `qcc` in WSL on Windows.
On Windows, make sure Docker Desktop is in Linux container mode or the Podman
machine is running. The output directory must be accessible to the container
engine for a read-write [bind mount](https://docs.docker.com/engine/storage/bind-mounts/).
Use a local engine; a remote daemon cannot
mount an arbitrary directory from the Julia client. In rootless Docker or with
SELinux, the mount may require local permissions or labeling configuration.
The first container run builds an image locally from the official Basilisk
source and requires network access. Subsequent solver runs use that local image
with networking disabled. The image build records the source tarball hash;
`build_basilisk_image(; source_sha256=...)` can require a specific hash of the
current upstream archive. For reproducibility, also keep the actual source
archive and record the image ID or native Basilisk revision used.

For WSL, use a Windows output directory accessible inside the distro, and pass
the **Linux** compiler path if the distro's noninteractive `PATH` does not
include `qcc`:

```julia
result = simulate_raindrop(4e-3; backend=:wsl, wsl_distribution="Ubuntu",
    qcc="/home/me/basilisk/src/qcc", output_dir=raw"D:\raindrop-results")
```

## Run And Export

```julia
using ParticleModels

result = simulate_raindrop(4e-3; duration_s=0.02, maxlevel=9, output_dir="results")
last(result.history)
particle = raindrop_snapshot(result)
export_obj(joinpath(result.directory, "raindrop.obj"), particle.shape)

dda = to_dda_dipoles(particle; dx=0.1e-3, frequency=10e9)
fdtd = to_fdtd_grid(particle; dx=0.1e-3, frequency=10e9)

# In an environment with TransitionMatrices.jl installed:
using TransitionMatrices
tm_shape = to_transition_matrices_shape(particle; frequency=10e9)
```

The [standalone example](https://github.com/JuliaRemoteSensing/ParticleModels.jl/blob/main/examples/example_basilisk_raindrop.jl)
also writes a shaded view: `julia --project=. examples/example_basilisk_raindrop.jl results`.

The three adapters create solver inputs; they do not run an electromagnetic
simulation in this example. The output directory contains `settings.txt`, the
driver source, `solver.log`, `history.csv`, `interface_facets.dat` and
`profile.csv`. The facets are Basilisk's dimensionless axial/radial PLIC segments
in global solver coordinates (multiply by the input diameter for meters).
`history.csv` uses SI units. The reconstructed geometry is translated to the
final liquid centroid; its `+z` axis points up. `profile.csv` contains radii in
meters at uniformly spaced polar angles. It estimates the interpolated
`f = 0.5` contour, not an exact join of PLIC segments. If a ray does not have a
single detected crossing, or the profile volume differs from the final VOF
volume by more than 5%, conversion is disabled and the raw data remain.

## Model And Verification

The driver uses the axisymmetric incompressible two-phase equations, with
geometric VOF advection, momentum-conserving transport, variable density and
viscosity, surface tension and reduced gravity. The axial direction is
Basilisk's `x`; radial `y >= 0` is the cylindrical coordinate. The far
boundaries of this finite domain use the solver's impermeable symmetry
conditions (free slip); the axis is a symmetry line. The initial water-air
interface is a sphere or a volume-equivalent spheroid, with both fluids at
rest. This is a transient release, not an atmospheric terminal-fall or breakup
model. Axisymmetry cannot represent asymmetric wake or breakup modes.

With diameter ``D``, water density ``\rho_w`` and surface tension ``\sigma``,
the code uses capillary scales

```math
U_c = \sqrt{\frac{\sigma}{\rho_w D}}, \qquad
t_c = \frac{D}{U_c}, \qquad
Bo = \frac{(\rho_w - \rho_a)gD^2}{\sigma}.
```

The raw volume is ``V=2\pi\int f\,r\,\mathrm d r\,\mathrm d z``.
The smallest possible cell width is ``L/2^{\ell_{\max}}`` for domain side
length ``L``. For quantitative results, compare at least two successive values
of `maxlevel` at fixed domain, and separately enlarge `domain_diameters` at
comparable cell width. Check the volume history, shape and region of interest.
An opt-in solver test checks a stationary spherical control and gravitational
fall with refinement, but is not a validation against wind-tunnel data.

Implementation references: [Basilisk AXI](https://basilisk.fr/src/axi.h),
[Basilisk momentum-conserving advection](https://basilisk.fr/src/navier-stokes/conserving.h),
and [Basilisk reduced gravity](https://basilisk.fr/src/reduced.h).

## How To Cite

Cite the version or commit of ParticleModels.jl and the
[Basilisk](https://basilisk.fr/) software. Record the Basilisk source revision
or archive hash. For the adaptive VOF method, cite Popinet (2009),
*J. Comput. Phys.* **228**(16), 5838-5866,
[doi:10.1016/j.jcp.2009.04.042](https://doi.org/10.1016/j.jcp.2009.04.042),
which originally presented the method in Gerris. For surface-tension methods,
cite Popinet (2018), *Annu. Rev. Fluid Mech.* **50**, 49-75,
[doi:10.1146/annurev-fluid-122316-045034](https://doi.org/10.1146/annurev-fluid-122316-045034).
These references describe the numerical methods; they do not validate the
specific raindrop case against measurements.
