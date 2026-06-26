"""
    ConstantPermittivity(eps_complex)

Frequency-independent complex relative permittivity model.
"""
struct ConstantPermittivity{T<:Complex} <: AbstractDielectricModel
    eps_complex::T
end

ConstantPermittivity(eps_complex::Number) =
    ConstantPermittivity{ComplexF64}(ComplexF64(eps_complex))

"""
    epsilon(model, frequency, temperature)

Evaluate complex relative permittivity at frequency in Hz and temperature in K.
"""
epsilon(model::AbstractDielectricModel, frequency::Real, temperature::Real) =
    throw(MethodError(epsilon, (model, frequency, temperature)))

epsilon(model::AbstractDielectricModel; frequency=0.0, temperature=293.15) =
    epsilon(model, frequency, temperature)

epsilon(model::ConstantPermittivity, frequency::Real, temperature::Real) =
    model.eps_complex

"""
    refractive_index_to_epsilon(m)

Convert complex refractive index to relative permittivity.
"""
refractive_index_to_epsilon(m::Number) = ComplexF64(m)^2

"""
    epsilon_to_refractive_index(eps)

Convert relative permittivity to the refractive-index branch with non-negative
real part.
"""
function epsilon_to_refractive_index(eps::Number)
    m = sqrt(ComplexF64(eps))
    return real(m) < 0 || (iszero(real(m)) && imag(m) < 0) ? -m : m
end

"""
    loss_tangent(eps)

Return `abs(imag(eps)) / real(eps)`.
"""
loss_tangent(eps::Number) = abs(imag(eps)) / real(eps)

"""
    complex_permittivity(real_eps, imag_eps)

Construct a complex relative permittivity from real and imaginary parts.
"""
complex_permittivity(real_eps::Real, imag_eps::Real) =
    ComplexF64(real_eps, imag_eps)
