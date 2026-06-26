# Julia General Registry Registration

This package is prepared for registration as:

```toml
name = "ParticleModels"
uuid = "a77e4914-8514-4beb-ad88-b7b850cc6d59"
version = "0.1.0"
```

Target repository:

```text
https://github.com/JuliaRemoteSensing/ParticleModels.jl
```

## Pre-Registration Checklist

- Repository name is `ParticleModels.jl`.
- Package source is at the repository root, not inside a subdirectory.
- `Project.toml` has `name`, `uuid`, `authors`, and `version`.
- All dependencies and weak dependencies have upper-bounded `[compat]` entries.
- The package has an OSI-approved license file.
- `using ParticleModels` works from a clean environment.
- `Pkg.test()` passes.
- GitHub Actions CI passes on the default branch.
- TagBot workflow is installed before registration is merged.

## How To Register

1. Create `https://github.com/JuliaRemoteSensing/ParticleModels.jl`.
2. Push this package directory as the repository root.
3. Install or enable the Julia Registrator GitHub App for the repository.
4. Open a GitHub issue or commit comment containing:

   ```text
   @JuliaRegistrator register
   ```

5. Wait for the generated pull request in `JuliaRegistries/General`.
6. Address any RegistryCI AutoMerge comments.
7. After the General registry PR merges, TagBot will create the corresponding
   GitHub tag/release.

## Notes

- Julia's General registry does not reserve names separately from registration;
  registering an initial release is the practical way to claim the package name.
- The first release can be small, but it should be installable, tested, licensed,
  and documented enough that users can run examples.
- If the registry asks for name clarification, use the description:
  "Particle geometry and dielectric preprocessing for electromagnetic scattering
  and remote-sensing applications."
