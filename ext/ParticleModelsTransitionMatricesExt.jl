module ParticleModelsTransitionMatricesExt

import ParticleModels
import TransitionMatrices

function _relative_refractive_index(particle::ParticleModels.Particle;
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im)
    eps_particle = ParticleModels.epsilon_at(particle.medium, 0.0, 0.0, 0.0,
        frequency, temperature)
    return ParticleModels.epsilon_to_refractive_index(eps_particle / ComplexF64(epsilon_medium))
end

function ParticleModels.to_transition_matrices_shape(
        particle::ParticleModels.Particle{<:ParticleModels.Sphere};
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im)
    m = _relative_refractive_index(particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium)
    r = particle.shape.radius
    return TransitionMatrices.Spheroid(r, r, m)
end

function ParticleModels.to_transition_matrices_shape(
        particle::ParticleModels.Particle{<:ParticleModels.Spheroid};
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im)
    m = _relative_refractive_index(particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium)
    return TransitionMatrices.Spheroid(particle.shape.a, particle.shape.c, m)
end

function ParticleModels.to_transition_matrices_shape(
        particle::ParticleModels.Particle{<:ParticleModels.Cylinder};
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im)
    m = _relative_refractive_index(particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium)
    return TransitionMatrices.Cylinder(particle.shape.radius, particle.shape.height, m)
end

function ParticleModels.to_transition_matrices_shape(
        particle::ParticleModels.Particle{<:ParticleModels.HexagonalPrism};
        frequency::Real=0.0, temperature::Real=293.15,
        epsilon_medium::Number=1.0 + 0im)
    m = _relative_refractive_index(particle; frequency=frequency,
        temperature=temperature, epsilon_medium=epsilon_medium)
    side_length = particle.shape.basal_radius
    return TransitionMatrices.Prism(6, side_length, particle.shape.height, m)
end

end
