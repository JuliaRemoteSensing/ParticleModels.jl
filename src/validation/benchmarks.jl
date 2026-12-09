"""
    relative_error(value, reference)

Return a scale-aware relative error. If the reference is numerically zero, the
absolute error is returned.
"""
function relative_error(value, reference)
    scale = max(abs(reference), eps(Float64))
    return abs(value - reference) / scale
end

"""
    mesh_volume_error(shape; resolution=:medium)

Compare the volume of `to_mesh(shape)` against `volume(shape)`. This is useful
for CPC-style geometry validation tables because it verifies that a rendered or
exported mesh preserves the analytic/algorithmic volume of the particle.
"""
function mesh_volume_error(shape::AbstractParticleShape; resolution=:medium)
    reference = volume(shape)
    mesh_value = _mesh_volume(to_mesh(shape; resolution=resolution))
    return (
        shape=string(nameof(typeof(shape))),
        resolution=resolution,
        reference=reference,
        mesh=mesh_value,
        relative_error=relative_error(mesh_value, reference),
    )
end

"""
    geometry_validation_table(shapes; resolution=:medium)

Return a vector of named tuples produced by `mesh_volume_error` for a collection
of shapes.
"""
geometry_validation_table(shapes; resolution=:medium) =
    [mesh_volume_error(shape; resolution=resolution) for shape in shapes]

"""
    rayleigh_sphere_benchmark(radius, epsilon_particle; wavelength,
        epsilon_medium=1+0im)

Analytic Rayleigh-limit benchmark for a homogeneous dielectric sphere.

For size parameter ``x = k a`` and contrast factor

```math
A = \\frac{\\epsilon_p - \\epsilon_m}
         {\\epsilon_p + 2\\epsilon_m},
```

the scattering efficiency and cross section are

```math
Q_\\mathrm{sca} = \\frac{8}{3}x^4 |A|^2, \\qquad
C_\\mathrm{sca} = \\pi a^2 Q_\\mathrm{sca}.
```

This small-particle benchmark is independent of `TransitionMatrices.jl` and is
intended as a lightweight validation point for CPC reproducibility tests.
"""
function rayleigh_sphere_benchmark(radius::Real, epsilon_particle::Number;
        wavelength::Real, epsilon_medium::Number=1.0 + 0im)
    a = _require_positive("radius", radius)
    λ = _require_positive("wavelength", wavelength)
    eps_p = ComplexF64(epsilon_particle)
    eps_m = ComplexF64(epsilon_medium)
    n_medium = epsilon_to_refractive_index(eps_m)
    x = 2pi * real(n_medium) * a / λ
    contrast = (eps_p - eps_m) / (eps_p + 2eps_m)
    q_sca = 8 / 3 * x^4 * abs2(contrast)
    q_ext = max(0.0, -4 * x * imag(contrast))
    q_abs = max(0.0, q_ext - q_sca)
    area = pi * a^2
    return (
        radius=a,
        wavelength=λ,
        size_parameter=x,
        contrast=contrast,
        q_sca=q_sca,
        q_ext=q_ext,
        q_abs=q_abs,
        c_sca=area * q_sca,
        c_ext=area * q_ext,
        c_abs=area * q_abs,
    )
end

"""
    rayleigh_sphere_benchmark(particle::Particle; wavelength, frequency, temperature)

Evaluate the Rayleigh-limit benchmark for a homogeneous spherical particle.
"""
function rayleigh_sphere_benchmark(particle::Particle{<:Sphere};
        wavelength::Real, frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im)
    eps_value = epsilon_at(particle.medium, 0.0, 0.0, 0.0, frequency, temperature)
    return rayleigh_sphere_benchmark(particle.shape.radius, eps_value;
        wavelength=wavelength, epsilon_medium=epsilon_medium)
end

"""
    mixing_endpoint_validation(model, materials; host=1, frequency=0, temperature=293.15)

Return endpoint checks for an effective-medium model: when a single material has
unit volume fraction, the effective permittivity should return that material's
permittivity.
"""
function mixing_endpoint_validation(model::AbstractMixingModel, materials;
        frequency::Real=0.0, temperature::Real=293.15)
    mats = _material_list(materials)
    values = NamedTuple[]
    for i in eachindex(mats)
        fractions = zeros(Float64, length(mats))
        fractions[i] = 1.0
        expected = epsilon(mats[i], frequency, temperature)
        actual = effective_permittivity(model, mats, fractions;
            frequency=frequency, temperature=temperature)
        push!(values, (
            index=i,
            expected=expected,
            actual=actual,
            relative_error=relative_error(actual, expected),
        ))
    end
    return values
end
