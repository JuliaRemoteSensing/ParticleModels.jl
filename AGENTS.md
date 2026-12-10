# Repository Guidelines

## Verification Commands

- Full unit test suite:
  ```bash
  julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
  ```
- Documentation build (enforces `checkdocs = :exports`):
  ```bash
  DOCUMENTER_SKIP_DEPLOY=true julia --startup-file=no --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate(); include("docs/make.jl")'
  ```

## Architecture & Conventions

- Keep core `ParticleModels.jl` zero-dependency (stdlib only); solver bridges live in `ext/` via `[weakdeps]`.
- Organize `src/` subdirectories in `snake_case.jl` with an `index.jl` entrypoint per domain (`geometry/`, `dielectrics/`, `media/`, `mixing/`, `io/`, `adapters/`, `validation/`, `visualization/`).
- Every exported symbol must have a docstring (`checkdocs = :exports`).
- Frequency-dependent dielectric models default to physics `e^{-iωt}` (`ε' + iε''`, `convention=:exp_minus_iwt`, matching `TransitionMatrices.jl`, ADDA, DDSCAT, and IGOM) and support `convention=:exp_plus_iwt`; solver adapters additionally enforce passive `Im(m) >= 0` by default (`passive=true`).
