"""
    LayeredMedium(radii, materials)

Radial layered medium. `radii[i]` is the outer radius of `materials[i]`.
"""
struct LayeredMedium{D<:AbstractDielectricModel} <: AbstractMediumModel
    radii::Vector{Float64}
    materials::Vector{D}
end

function LayeredMedium(radii, materials)
    rs = Float64.(collect(radii))
    isempty(rs) && throw(ArgumentError("LayeredMedium needs at least one layer"))
    all(>(0), rs) || throw(ArgumentError("layer radii must be positive"))
    all(rs[i] < rs[i + 1] for i in 1:(length(rs) - 1)) ||
        throw(ArgumentError("layer radii must be strictly increasing"))
    mats = [_as_dielectric(m) for m in materials]
    length(mats) == length(rs) ||
        throw(ArgumentError("number of materials must match number of radii"))
    return LayeredMedium{AbstractDielectricModel}(rs, AbstractDielectricModel[mats...])
end

function epsilon_at(medium::LayeredMedium, x::Real, y::Real, z::Real,
        frequency::Real, temperature::Real)
    r = _radius3(x, y, z)
    for (i, radius) in enumerate(medium.radii)
        r <= radius && return epsilon(medium.materials[i], frequency, temperature)
    end
    return epsilon(last(medium.materials), frequency, temperature)
end
