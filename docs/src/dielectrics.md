# Dielectrics

The dielectric API is:

```julia
epsilon(model, frequency, temperature)
```

where `frequency` is in Hz and `temperature` is in K.

Milestone 1 implements `ConstantPermittivity`:

```math
\epsilon_r(f,T) = \epsilon_{\mathrm{const}}.
```

Utilities:

- `refractive_index_to_epsilon(m)`: ``\epsilon_r=m^2``.
- `epsilon_to_refractive_index(eps)`: square-root branch with non-negative real part.
- `loss_tangent(eps)`: ``|\operatorname{Im}\epsilon|/\operatorname{Re}\epsilon``.
- `complex_permittivity(real_eps, imag_eps)`.

Debye, water, ice, and snow models are reserved for Milestone 2.
