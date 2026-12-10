function _check_time_convention(convention::Symbol)
    (convention === :exp_plus_iwt || convention === :exp_minus_iwt) ||
        throw(ArgumentError("convention must be :exp_plus_iwt or :exp_minus_iwt, got :$convention"))
    return convention
end

@inline function _pack_permittivity(eps_re::Float64, eps_loss::Float64, convention::Symbol)
    return convention === :exp_plus_iwt ? ComplexF64(eps_re, -eps_loss) : ComplexF64(eps_re, eps_loss)
end

"""
    SingleDebyeModel(eps_s, eps_inf, f_relax; convention=:exp_minus_iwt)

Single-relaxation Debye complex relative permittivity model:
``\\varepsilon(f) = \\varepsilon_\\infty + \\frac{\\varepsilon_s - \\varepsilon_\\infty}{1 \\mp i f / f_{\\mathrm{relax}}}``,
where `f_relax` is the relaxation frequency in Hz and `convention` selects
`:exp_minus_iwt` (physics ``\\varepsilon' + i\\varepsilon''``, default, matching
`TransitionMatrices.jl` / ADDA / DDSCAT) or `:exp_plus_iwt` (engineering
``\\varepsilon' - i\\varepsilon''``).
"""
struct SingleDebyeModel <: AbstractDielectricModel
    eps_s::Float64
    eps_inf::Float64
    f_relax::Float64
    convention::Symbol
    function SingleDebyeModel(eps_s::Real, eps_inf::Real, f_relax::Real;
            convention::Symbol=:exp_minus_iwt)
        es = Float64(eps_s)
        ei = Float64(eps_inf)
        fr = Float64(f_relax)
        (isfinite(es) && es > 0) || throw(ArgumentError("eps_s must be finite and positive"))
        (isfinite(ei) && ei > 0) || throw(ArgumentError("eps_inf must be finite and positive"))
        es >= ei || throw(ArgumentError("eps_s ($es) must be >= eps_inf ($ei)"))
        (isfinite(fr) && fr > 0) || throw(ArgumentError("f_relax must be finite and positive"))
        return new(es, ei, fr, _check_time_convention(convention))
    end
end

function epsilon(model::SingleDebyeModel, frequency::Real, temperature::Real)
    f = Float64(frequency)
    (isfinite(f) && f >= 0) || throw(ArgumentError("frequency must be finite and non-negative"))
    r = f / model.f_relax
    denom = 1.0 + r * r
    d = model.eps_s - model.eps_inf
    eps_re = model.eps_inf + d / denom
    eps_loss = d * r / denom
    return _pack_permittivity(eps_re, eps_loss, model.convention)
end

"""
    DoubleDebyeModel(eps_s, eps_1, eps_inf, f_1, f_2; convention=:exp_minus_iwt)

Double-relaxation Debye complex relative permittivity model with relaxation
frequencies `f_1` and `f_2` in Hz.
"""
struct DoubleDebyeModel <: AbstractDielectricModel
    eps_s::Float64
    eps_1::Float64
    eps_inf::Float64
    f_1::Float64
    f_2::Float64
    convention::Symbol
    function DoubleDebyeModel(eps_s::Real, eps_1::Real, eps_inf::Real,
            f_1::Real, f_2::Real; convention::Symbol=:exp_minus_iwt)
        es, e1, ei = Float64(eps_s), Float64(eps_1), Float64(eps_inf)
        fa, fb = Float64(f_1), Float64(f_2)
        all(v -> isfinite(v) && v > 0, (es, e1, ei, fa, fb)) ||
            throw(ArgumentError("DoubleDebyeModel parameters must be finite and positive"))
        (es >= e1 && e1 >= ei) ||
            throw(ArgumentError("DoubleDebyeModel requires eps_s >= eps_1 >= eps_inf"))
        return new(es, e1, ei, fa, fb, _check_time_convention(convention))
    end
end

function epsilon(model::DoubleDebyeModel, frequency::Real, temperature::Real)
    f = Float64(frequency)
    (isfinite(f) && f >= 0) || throw(ArgumentError("frequency must be finite and non-negative"))
    r1 = f / model.f_1
    r2 = f / model.f_2
    d1 = 1.0 + r1 * r1
    d2 = 1.0 + r2 * r2
    a1 = model.eps_s - model.eps_1
    a2 = model.eps_1 - model.eps_inf
    eps_re = model.eps_inf + a1 / d1 + a2 / d2
    eps_loss = a1 * r1 / d1 + a2 * r2 / d2
    return _pack_permittivity(eps_re, eps_loss, model.convention)
end
