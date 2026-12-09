"""
    EMAMixing(; method=:bruggeman, host=1)

Unified effective-medium approximation wrapper. `method=:bruggeman` uses the
self-consistent Bruggeman formula; `method=:maxwell_garnett` uses a host-based
Maxwell-Garnett formula.
"""
Base.@kwdef struct EMAMixing <: AbstractMixingModel
    method::Symbol = :bruggeman
    host::Int = 1
    tolerance::Float64 = 1e-12
    max_iterations::Int = 100
end

function _effective_permittivity(model::EMAMixing, eps_values, fractions)
    if model.method == :bruggeman
        return _effective_permittivity(BruggemanMixing(;
            tolerance=model.tolerance,
            max_iterations=model.max_iterations,
        ), eps_values, fractions)
    elseif model.method in (:maxwell_garnett, :mg)
        return _effective_permittivity(MaxwellGarnettMixing(; host=model.host),
            eps_values, fractions)
    end
    throw(ArgumentError("unknown EMA method $(model.method)"))
end
