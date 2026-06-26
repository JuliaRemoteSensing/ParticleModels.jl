"""
    HomogeneousMedium(material)

Medium with the same dielectric response everywhere inside the particle.
`material` can be an `AbstractDielectricModel` or a complex permittivity value.
"""
struct HomogeneousMedium{D<:AbstractDielectricModel} <: AbstractMediumModel
    material::D
end

HomogeneousMedium(eps_complex::Number) =
    HomogeneousMedium(ConstantPermittivity(eps_complex))

epsilon(medium::HomogeneousMedium, frequency::Real, temperature::Real) =
    epsilon(medium.material, frequency, temperature)

epsilon(medium::HomogeneousMedium; frequency=0.0, temperature=293.15) =
    epsilon(medium, frequency, temperature)

epsilon_at(medium::HomogeneousMedium, x::Real, y::Real, z::Real,
    frequency::Real, temperature::Real) =
    epsilon(medium.material, frequency, temperature)
