# ── Optical / IR Refractive-Index Table Loaders (Warren-Brandt / OPAC / CSV) ─

const _SPEED_OF_LIGHT_SI = 299792458.0

function _x_to_frequency_hz(x::Float64, x_unit::Symbol)
    isfinite(x) || throw(ArgumentError("spectral coordinate must be finite (got $x)"))
    if x_unit === :hz
        x >= 0.0 || throw(ArgumentError("frequency in Hz must be non-negative"))
        return x
    elseif x_unit === :ghz
        x >= 0.0 || throw(ArgumentError("frequency in GHz must be non-negative"))
        return x * 1.0e9
    elseif x_unit === :m
        x > 0.0 || throw(ArgumentError("wavelength in m must be positive"))
        return _SPEED_OF_LIGHT_SI / x
    elseif x_unit === :um
        x > 0.0 || throw(ArgumentError("wavelength in μm must be positive"))
        return _SPEED_OF_LIGHT_SI / (x * 1.0e-6)
    elseif x_unit === :nm
        x > 0.0 || throw(ArgumentError("wavelength in nm must be positive"))
        return _SPEED_OF_LIGHT_SI / (x * 1.0e-9)
    else
        throw(ArgumentError("unsupported x_unit :$x_unit (expected :um, :nm, :m, :ghz, or :hz)"))
    end
end

"""
    parse_refractive_index_table(src; format=:whitespace, x_unit=:um,
                                 columns=(1, 2, 3), comment='#', skip_header=0,
                                 convention=:exp_minus_iwt, log_frequency=true,
                                 clamp_bounds=false) -> TabulatedPermittivity

Parse an ASCII/CSV optical or microwave refractive-index table `(x, n, k)` from
an `IO` stream or `AbstractString` into a [`TabulatedPermittivity`](@ref).

Supports standard published formats without external dependencies:
- Warren & Brandt (2008) ice optical constants (`format=:whitespace, x_unit=:um`)
- `refractiveindex.info` CSV tables (`format=:csv, x_unit=:um, skip_header=1`)
- OPAC aerosol tables (`format=:whitespace, x_unit=:um`)

Imaginary refractive index `k` is treated as passive absorption (`abs(k)`) and
signed according to `convention` (`:exp_minus_iwt` default -> `Im(ε) >= 0`).
"""
function parse_refractive_index_table(io::IO; format::Symbol=:whitespace,
        x_unit::Symbol=:um, columns::NTuple{3,Int}=(1, 2, 3),
        comment::Char='#', skip_header::Integer=0,
        convention::Symbol=:exp_minus_iwt,
        log_frequency::Bool=true, clamp_bounds::Bool=false)
    (format === :whitespace || format === :csv) ||
        throw(ArgumentError("format must be :whitespace or :csv (got :$format)"))
    _check_time_convention(convention)
    skip_n = Int(skip_header)
    skip_n >= 0 || throw(ArgumentError("skip_header must be >= 0"))
    c_x, c_n, c_k = columns
    max_col = max(c_x, c_n, c_k)
    min(c_x, c_n, c_k) >= 1 || throw(ArgumentError("column indices must be >= 1"))
    (c_x != c_n && c_x != c_k && c_n != c_k) ||
        throw(ArgumentError("columns must specify three distinct indices, got $columns"))

    freqs = Float64[]
    epsilons = ComplexF64[]
    line_no = 0
    for raw_line in eachline(io)
        line_no += 1
        line_no <= skip_n && continue
        line = strip(line_no == 1 ? lstrip(raw_line, '\ufeff') : raw_line)
        (isempty(line) || startswith(line, comment)) && continue
        cpos = findfirst(==(comment), line)
        if cpos !== nothing
            line = strip(SubString(line, 1, prevind(line, cpos)))
            isempty(line) && continue
        end
        parts = format === :csv ? split(line, ',') : split(line)
        length(parts) >= max_col ||
            throw(ArgumentError("line $line_no has $(length(parts)) columns, expected at least $max_col"))
        _parse_num(s) = begin
            tok = replace(strip(strip(s), ['"', '\'']), 'D' => 'e', 'd' => 'e')
            val = tryparse(Float64, tok)
            (val === nothing || !isfinite(val)) &&
                throw(ArgumentError("line $line_no contains invalid numeric token $(repr(s))"))
            val
        end
        x_val = _parse_num(parts[c_x])
        n_val = _parse_num(parts[c_n])
        k_val = abs(_parse_num(parts[c_k]))
        n_val >= 0.0 ||
            throw(ArgumentError("line $line_no has negative real refractive index n = $n_val"))
        f_hz = _x_to_frequency_hz(x_val, x_unit)
        isfinite(f_hz) || throw(ArgumentError("line $line_no overflows frequency conversion"))
        m = convention === :exp_minus_iwt ? ComplexF64(n_val, k_val) : ComplexF64(n_val, -k_val)
        push!(freqs, f_hz)
        push!(epsilons, m * m)
    end
    return TabulatedPermittivity(freqs, epsilons;
        log_frequency=log_frequency, clamp_bounds=clamp_bounds)
end

parse_refractive_index_table(str::AbstractString; kwargs...) =
    parse_refractive_index_table(IOBuffer(str); kwargs...)

"""
    load_refractive_index_table(path::AbstractString; kwargs...) -> TabulatedPermittivity

Load an ASCII/CSV optical or microwave refractive-index table from `path` into
a [`TabulatedPermittivity`](@ref). See [`parse_refractive_index_table`](@ref)
for all keyword options.
"""
function load_refractive_index_table(path::AbstractString; kwargs...)
    return open(path, "r") do io
        parse_refractive_index_table(io; kwargs...)
    end
end
