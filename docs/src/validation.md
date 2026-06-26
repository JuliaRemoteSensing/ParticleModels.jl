# Validation

ParticleModels.jl includes deterministic validation helpers for CPC-style
reproducibility:

```julia
mesh_volume_error(Sphere(1.0); resolution=:high)
geometry_validation_table([Sphere(1.0), Spheroid(1.0, 0.6)])
rayleigh_sphere_benchmark(0.01, 3.17 - 0.003im; wavelength=1.0)
mixing_endpoint_validation(LooyengaMixing(), [1.0 + 0im, 3.17 - 0.003im])
```

## Mesh Volume Validation

For closed meshes, `mesh_volume_error` compares the volume computed from the
triangulated surface with the analytic or algorithmic `volume(shape)` value:

```math
\delta_V =
\frac{|V_\mathrm{mesh} - V_\mathrm{ref}|}{|V_\mathrm{ref}|}.
```

This catches mesh-orientation and discretization problems before exported OBJ,
STL, or VTK files are used by scattering solvers.

## Rayleigh Sphere Benchmark

For a homogeneous sphere in the small-particle limit, the validation helper uses

```math
A = \frac{\epsilon_p - \epsilon_m}{\epsilon_p + 2\epsilon_m},
\qquad
Q_\mathrm{sca} = \frac{8}{3}x^4 |A|^2,
\qquad
C_\mathrm{sca} = \pi a^2 Q_\mathrm{sca}.
```

These formulae provide a solver-independent check of the material convention
and size-parameter normalization.

## Reproducible Report

Run:

```julia
julia --project=. benchmark/run_validation.jl
```

The script writes CSV tables and `validation_report.md` to
`benchmark/output/`. The generated tables are suitable for the validation
section of a CPC manuscript and for release-regression checks.
