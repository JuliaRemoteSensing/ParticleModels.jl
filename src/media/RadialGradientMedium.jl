"""
    RadialGradientMedium(inner, outer; radius=1.0, power=1.0)

Continuous radial interpolation between two dielectric models.
"""
struct RadialGradientMedium{I<:AbstractDielectricModel,O<:AbstractDielectricModel} <:
       AbstractMediumModel
    inner::I
    outer::O
    radius::Float64
    power::Float64
    function RadialGradientMedium(inner, outer; radius::Real=1.0, power::Real=1.0)
        r = _require_positive("gradient radius", radius)
        p = _require_positive("gradient power", power)
        i = _as_dielectric(inner)
        o = _as_dielectric(outer)
        return new{typeof(i),typeof(o)}(i, o, r, p)
    end
end

function epsilon_at(medium::RadialGradientMedium, x::Real, y::Real, z::Real,
        frequency::Real, temperature::Real)
    t = clamp(_radius3(x, y, z) / medium.radius, 0, 1)^medium.power
    eps_inner = epsilon(medium.inner, frequency, temperature)
    eps_outer = epsilon(medium.outer, frequency, temperature)
    return (1 - t) * eps_inner + t * eps_outer
end
