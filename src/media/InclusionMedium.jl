"""
    SphericalInclusion(center, radius, material)

Spherical inclusion used by `InclusionMedium`.
"""
struct SphericalInclusion{D<:AbstractDielectricModel}
    center::Point3
    radius::Float64
    material::D
    function SphericalInclusion(center, radius::Real, material)
        r = _require_positive("inclusion radius", radius)
        m = _as_dielectric(material)
        return new{typeof(m)}(_point3(center), r, m)
    end
end

"""
    InclusionMedium(background, inclusions)

Background medium with spherical inclusions. Later inclusions override earlier
ones when they overlap.
"""
struct InclusionMedium{B<:AbstractDielectricModel} <: AbstractMediumModel
    background::B
    inclusions::Vector{SphericalInclusion}
end

function InclusionMedium(background, inclusions)
    bg = _as_dielectric(background)
    return InclusionMedium{typeof(bg)}(bg, SphericalInclusion[inclusions...])
end

function epsilon_at(medium::InclusionMedium, x::Real, y::Real, z::Real,
        frequency::Real, temperature::Real)
    for inclusion in Iterators.reverse(medium.inclusions)
        cx, cy, cz = inclusion.center
        if (x - cx)^2 + (y - cy)^2 + (z - cz)^2 <= inclusion.radius^2
            return epsilon(inclusion.material, frequency, temperature)
        end
    end
    return epsilon(medium.background, frequency, temperature)
end
