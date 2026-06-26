# Validation Benchmarks

Run from the package root:

```julia
julia --project=. benchmark/run_validation.jl
```

The script writes reproducible CSV tables and a Markdown report to
`benchmark/output/`.

Current benchmark categories:

- closed-mesh volume error for representative analytic and snow-crystal shapes;
- Rayleigh-limit scattering efficiencies for homogeneous spheres;
- endpoint checks for effective-medium mixing models.

These files are intended to support the CPC manuscript validation section and
to provide small, deterministic regression cases for future releases.
