"""
    BMAMixing(; background=1, inclusion=2)

Background/Bulk Mixing Approximation. This implementation uses the
Maxwell-Garnett form with an explicit background and one or more inclusions.
"""
Base.@kwdef struct BMAMixing <: AbstractMixingModel
    background::Int = 1
end

function _effective_permittivity(model::BMAMixing, eps_values, fractions)
    1 <= model.background <= length(eps_values) ||
        throw(ArgumentError("background index is out of bounds"))
    return _effective_permittivity(MaxwellGarnettMixing(; host=model.background),
        eps_values, fractions)
end
