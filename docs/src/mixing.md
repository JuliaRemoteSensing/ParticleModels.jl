# Mixing

Effective-medium models use the interface:

```julia
mix(model, materials, fractions; frequency, temperature)
effective_permittivity(model, materials, fractions; frequency, temperature)
```

Implemented models:

- `MaxwellGarnettMixing`
- `BruggemanMixing`
- `LooyengaMixing`
- `BMAMixing`
- `EMAMixing`
- `wiener_bounds`
- `PolderVanSantenMixing`
- `SelfConsistentMixing`
- `SihvolaMixing`
- `HanaiMixing`
- `RayleighMixing`

`EffectiveMedium(model, materials, fractions)` is an `AbstractDielectricModel`
and can be used directly inside `HomogeneousMedium`.

## Advanced Effective-Medium Models

`PolderVanSantenMixing` implements the self-consistent ellipsoidal formula of
Polder and van Santen:

```math
\sum_i f_i \frac{1}{3}\sum_{k=1}^{3}
\frac{\epsilon_i-\epsilon_e}
     {\epsilon_e + L_k(\epsilon_i-\epsilon_e)} = 0.
```

With `L_k=1/3`, this reduces to the spherical Bruggeman equation.

`SihvolaMixing` implements a host-inclusion ellipsoidal approximation:

```math
\epsilon_e = \epsilon_h +
\sum_{i\ne h}\frac{f_i}{3}\sum_{k=1}^{3}
\frac{\epsilon_h(\epsilon_i-\epsilon_h)}
     {\epsilon_h + (1-f_\mathrm{inc})L_k(\epsilon_i-\epsilon_h)} .
```

`HanaiMixing` implements the asymmetric Hanai-Bruggeman relation for a
continuous host and dispersed inclusions:

```math
\left(\frac{\epsilon_i-\epsilon_e}{\epsilon_i-\epsilon_h}\right)
\left(\frac{\epsilon_h}{\epsilon_e}\right)^{1/3} = 1-f .
```

`RayleighMixing` implements the dilute first-order polarizability sum:

```math
\epsilon_e = \epsilon_h\left[
1 + \sum_{i\ne h} f_i \sum_{k=1}^{3}
\frac{\epsilon_i-\epsilon_h}
     {\epsilon_h + L_k(\epsilon_i-\epsilon_h)}
\right].
```

References used for the implemented forms include Polder and van Santen
(1946), Sihvola and Kong (1988), Hanai (1960), and Rayleigh (1892).
