"""
    CoreShellMedium(core, shell; core_radius=0.5)

Spherical core-shell medium. The `core_radius` uses the same length unit as the
particle coordinates.
"""
struct CoreShellMedium{C<:AbstractDielectricModel,S<:AbstractDielectricModel} <:
       AbstractMediumModel
    core::C
    shell::S
    core_radius::Float64
    function CoreShellMedium(core, shell; core_radius::Real=0.5,
            core_radius_ratio::Union{Nothing,Real}=nothing)
        radius = isnothing(core_radius_ratio) ? Float64(core_radius) :
            Float64(core_radius_ratio)
        radius > 0 || throw(ArgumentError("core radius must be positive"))
        c = _as_dielectric(core)
        s = _as_dielectric(shell)
        return new{typeof(c),typeof(s)}(c, s, radius)
    end
end

function epsilon_at(medium::CoreShellMedium, x::Real, y::Real, z::Real,
        frequency::Real, temperature::Real)
    material = _radius3(x, y, z) <= medium.core_radius ? medium.core : medium.shell
    return epsilon(material, frequency, temperature)
end
