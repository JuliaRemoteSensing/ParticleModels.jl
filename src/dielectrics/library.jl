"""
    AirPermittivity(eps=1.0006+0im)

Constant relative permittivity of dry air (default `1.0006 + 0im`).
"""
struct AirPermittivity <: AbstractDielectricModel
    eps::ComplexF64
    AirPermittivity(eps::Number=1.0006 + 0im) = new(ComplexF64(eps))
end

epsilon(model::AirPermittivity, frequency::Real, temperature::Real) = model.eps

"""
    air_permittivity()

Return a default [`AirPermittivity`](@ref) dielectric model (`1.0006 + 0im`).
"""
air_permittivity() = AirPermittivity()

"""
    ice_permittivity(; convention=:exp_minus_iwt)

Return a Mätzler (2006) [`IcePermittivity`](@ref) dielectric model for pure ice.
"""
ice_permittivity(; convention::Symbol=:exp_minus_iwt) = IcePermittivity(; convention=convention)

"""
    water_permittivity(; convention=:exp_minus_iwt)

Return a Liebe, Hufford & Manabe (1991) [`WaterPermittivity`](@ref) double-Debye
dielectric model for pure liquid water.
"""
water_permittivity(; convention::Symbol=:exp_minus_iwt) = WaterPermittivity(; convention=convention)
