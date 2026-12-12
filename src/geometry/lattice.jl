const LatticeCell = NTuple{3,Int}
const _lattice_neighbors = ((1, 0, 0), (-1, 0, 0), (0, 1, 0),
    (0, -1, 0), (0, 0, 1), (0, 0, -1))

"""
    LatticeShape(cells; dx, origin=(-dx/2, -dx/2, -dx/2))

Union of cubic cells specified by triples of integer indices. `origin` is
the lower corner of cell `(0, 0, 0)`, and `dx` is its side length. By
default each supplied cell is centered at `dx .* index`. Repeated cells
are counted once. Cells are half open along each axis.
"""
struct LatticeShape <: AbstractParticleShape
    cells::Set{LatticeCell}
    dx::Float64
    origin::Point3
    low::LatticeCell
    high::LatticeCell

    function LatticeShape(cells; dx::Real, origin=(-dx / 2, -dx / 2, -dx / 2))
        spacing = _require_positive("dx", dx)
        isfinite(spacing) || throw(ArgumentError("dx must be finite"))
        length(origin) == 3 || throw(ArgumentError("origin must have three coordinates"))
        corner = _point3(origin)
        all(isfinite, corner) || throw(ArgumentError("origin must be finite"))
        occupied = Set{LatticeCell}()
        for cell in cells
            length(cell) == 3 && all(x -> x isa Integer, cell) ||
                throw(ArgumentError("lattice cells require three integer coordinates"))
            c = ntuple(a -> Int(cell[a]), 3)
            all(a -> typemin(Int) < a < typemax(Int), c) ||
                throw(ArgumentError("cell is too close to the integer limits"))
            push!(occupied, c)
        end
        isempty(occupied) && throw(ArgumentError("lattice must contain at least one cell"))
        low = ntuple(a -> minimum(c[a] for c in occupied), 3)
        high = ntuple(a -> maximum(c[a] for c in occupied), 3)
        for a in 1:3, i in (low[a], high[a])
            left, right = corner[a] + i * spacing, corner[a] + (i + 1) * spacing
            isfinite(left) && isfinite(right) && left < right ||
                throw(ArgumentError("lattice coordinates exceed floating-point resolution"))
        end
        return new(occupied, spacing, corner, low, high)
    end
end

_lattice_corner(s::LatticeShape, c) = ntuple(a -> s.origin[a] + s.dx * c[a], 3)
_lattice_step(c, d) = ntuple(a -> c[a] + d[a], 3)

bounding_box(s::LatticeShape) =
    (_lattice_corner(s, s.low), _lattice_corner(s, ntuple(a -> s.high[a] + 1, 3)))

function _lattice_cell(s::LatticeShape, x, y, z)
    points = (x, y, z)
    lo, hi = bounding_box(s)
    all(a -> lo[a] <= points[a] < hi[a], 1:3) || return nothing
    return ntuple(3) do a
        i = floor(Int, (points[a] - s.origin[a]) / s.dx)
        points[a] < s.origin[a] + i * s.dx && return i - 1
        points[a] >= s.origin[a] + (i + 1) * s.dx && return i + 1
        return i
    end
end

contains(s::LatticeShape, x::Real, y::Real, z::Real) =
    _lattice_cell(s, x, y, z) in s.cells

volume(s::LatticeShape) = length(s.cells) * s.dx^3

function surface_area(s::LatticeShape)
    exposed = sum(c -> count(d -> !(_lattice_step(c, d) in s.cells),
        _lattice_neighbors), s.cells)
    return exposed * s.dx^2
end

function to_mesh(s::LatticeShape; resolution=:medium)
    vertices = Point3[]
    faces = NTuple{3,Int}[]
    vertex_ids = Dict{LatticeCell,Int}()
    function vertex_id(corner)
        return get!(vertex_ids, corner) do
            push!(vertices, _lattice_corner(s, corner))
            length(vertices)
        end
    end
    for cell in sort!(collect(s.cells)), d in _lattice_neighbors
        _lattice_step(cell, d) in s.cells && continue
        a = findfirst(!iszero, d)
        b, c = mod1(a + 1, 3), mod1(a + 2, 3)
        v = ntuple(i -> cell[i] + (i == a && d[a] > 0), 3)
        corners = (v, ntuple(i -> v[i] + (i == b), 3),
            ntuple(i -> v[i] + (i == b || i == c), 3),
            ntuple(i -> v[i] + (i == c), 3))
        i, j, k, l = map(vertex_id, corners)
        if d[a] > 0
            push!(faces, (i, j, k), (i, k, l))
        else
            push!(faces, (i, k, j), (i, l, k))
        end
    end
    return SurfaceMesh(vertices, faces)
end

function voxelize(s::LatticeShape; dx::Real, padding::Real=0.0)
    dx == s.dx || return invoke(voxelize, Tuple{AbstractParticleShape}, s; dx, padding)
    isfinite(padding) && padding >= 0 ||
        throw(ArgumentError("padding must be finite and non-negative"))
    n = ceil(Int, padding / dx)
    first_cell = ntuple(a -> s.low[a] - n, 3)
    dims = ntuple(a -> s.high[a] - s.low[a] + 1 + 2n, 3)
    axes = ntuple(a -> [s.origin[a] + (i + 0.5) * dx
        for i in first_cell[a]:(first_cell[a] + dims[a] - 1)], 3)
    mask = falses(dims)
    for c in s.cells
        index = ntuple(a -> c[a] - first_cell[a] + 1, 3)
        mask[index...] = true
    end
    return VoxelGrid(axes..., mask, ones(ComplexF64, dims), s.dx,
        _lattice_corner(s, first_cell))
end
