"""
    read_lattice_shape(path_or_io; dx, origin=(-dx/2, -dx/2, -dx/2))

Read a whitespace-delimited, three-column integer lattice file such as the
uncompressed output of Leinonen's `aggregation.Aggregate.grid()`. Empty
lines and `#` comments are ignored. Supply the original lattice spacing.
"""
function read_lattice_shape(io::IO; dx::Real, kwargs...)
    cells = LatticeCell[]
    for (i, line) in enumerate(eachline(io))
        fields = split(first(split(line, '#'; limit=2)))
        isempty(fields) && continue
        length(fields) == 3 ||
            throw(ArgumentError("expected three integer coordinates on line $i"))
        coords = map(x -> tryparse(Int, x), fields)
        any(isnothing, coords) &&
            throw(ArgumentError("expected three integer coordinates on line $i"))
        push!(cells, Tuple(coords))
    end
    return LatticeShape(cells; dx, kwargs...)
end

read_lattice_shape(path::AbstractString; kwargs...) =
    open(io -> read_lattice_shape(io; kwargs...), path)
