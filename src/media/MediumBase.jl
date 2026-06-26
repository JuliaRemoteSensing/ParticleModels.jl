"""
    epsilon_at(medium, x, y, z, frequency, temperature)

Evaluate relative permittivity at a point. Coordinates use the same units as
the particle geometry, `frequency` is in Hz, and `temperature` is in K.
"""
epsilon_at(medium::AbstractMediumModel, x::Real, y::Real, z::Real,
    frequency::Real, temperature::Real) =
    throw(MethodError(epsilon_at, (medium, x, y, z, frequency, temperature)))

epsilon_at(medium::AbstractMediumModel, point, frequency::Real, temperature::Real) =
    epsilon_at(medium, point[1], point[2], point[3], frequency, temperature)

epsilon_at(medium::AbstractMediumModel, x::Real, y::Real, z::Real;
    frequency=0.0, temperature=293.15) =
    epsilon_at(medium, x, y, z, frequency, temperature)

epsilon_at(medium::AbstractMediumModel, point; frequency=0.0, temperature=293.15) =
    epsilon_at(medium, point[1], point[2], point[3], frequency, temperature)

_as_dielectric(model::AbstractDielectricModel) = model
_as_dielectric(eps::Number) = ConstantPermittivity(eps)

_radius3(x, y, z) = sqrt(x * x + y * y + z * z)
