function _as_lattice(shape::AbstractParticleShape, dx)
    grid = voxelize(shape; dx)
    cells = (Tuple(i - CartesianIndex(1, 1, 1)) for i in findall(grid.mask))
    return LatticeShape(cells; dx=grid.dx, origin=grid.origin)
end

function _as_lattice(shape::LatticeShape, dx)
    return dx == shape.dx ? shape : invoke(_as_lattice,
        Tuple{AbstractParticleShape,Any}, shape, dx)
end

struct _LatticeMeltMedium{I<:AbstractDielectricModel,W<:AbstractDielectricModel} <:
        AbstractMediumModel
    shape::LatticeShape
    melted::Set{LatticeCell}
    ice::I
    water::W
end

function epsilon_at(m::_LatticeMeltMedium, x::Real, y::Real, z::Real,
        frequency::Real, temperature::Real)
    cell = _lattice_cell(m.shape, x, y, z)
    cell in m.shape.cells || return 1.0 + 0im
    return epsilon(cell in m.melted ? m.water : m.ice, frequency, temperature)
end

# Fenwick tree for weighted sampling with local updates after each conversion.
function _melt_update!(tree, i, delta)
    while i <= length(tree)
        tree[i] += delta
        i += i & -i
    end
end

function _melt_choice(tree, ticket)
    i = 0
    bit = prevpow(2, length(tree))
    while bit > 0
        j = i + bit
        if j <= length(tree) && tree[j] < ticket
            i = j
            ticket -= tree[j]
        end
        bit >>= 1
    end
    return i + 1
end

_precipitation_seed(seed) = reinterpret(UInt64, Int64(seed)) ⊻ 0x243f6a8885a308d3

function _melt_cells(shape::LatticeShape, count_to_melt, seed)
    melted = Set{LatticeCell}()
    count_to_melt == 0 && return melted
    cells = sort!(collect(shape.cells))
    ids = Dict(c => i for (i, c) in enumerate(cells))
    weights = [10 * count(d -> !haskey(ids, _lattice_step(c, d)),
        _lattice_neighbors) for c in cells]
    tree = zeros(Int, length(cells))
    for (i, w) in enumerate(weights)
        _melt_update!(tree, i, w)
    end
    total = sum(weights)
    state = _precipitation_seed(seed)
    for _ in 1:count_to_melt
        state, u = _lcg_u01(state)
        i = _melt_choice(tree, floor(Int, u * total) + 1)
        cell = cells[i]
        push!(melted, cell)
        total -= weights[i]
        _melt_update!(tree, i, -weights[i])
        weights[i] = 0
        for d in _lattice_neighbors
            neighbor = _lattice_step(cell, d)
            j = get(ids, neighbor, 0)
            if j != 0 && !(neighbor in melted)
                weights[j] += 1
                total += 1
                _melt_update!(tree, j, 1)
            end
        end
    end
    return melted
end

"""
    lattice_melt_particle(shape; dx, melt_fraction, seed=1,
                          ice=ice_permittivity(), water=water_permittivity())

Build a spatial ice-water particle using the surface-first lattice rule of
[Ori et al. (2014), Eq. (5)](https://doi.org/10.1002/2014JD021616).
An ice cell is selected with weight `n_air + 0.1*n_water` over its six face
neighbours. `melt_fraction` is the occupied volume fraction, rounded to a
whole voxel. The lattice support stays fixed. Supply native `dx` for an
existing lattice, and a physical frequency and temperature when sampling
the default dielectric models.
"""
function lattice_melt_particle(shape::AbstractParticleShape; dx::Real, melt_fraction::Real,
        seed::Integer=1, ice=ice_permittivity(), water=water_permittivity())
    0 <= melt_fraction <= 1 || throw(ArgumentError("melt_fraction must be in [0, 1]"))
    lattice = _as_lattice(shape, dx)
    n = length(lattice.cells)
    melted = _melt_cells(lattice, round(Int, melt_fraction * n), seed)
    medium = _LatticeMeltMedium(lattice, melted, _as_dielectric(ice), _as_dielectric(water))
    return Particle(lattice, medium; metadata=Dict(:model => :surface_lattice_melt,
        :seed => Int(seed), :melt_fraction => length(melted) / n,
        :melted_voxels => length(melted)))
end

"""
    rimed_snow_particle(shape; dx, rime_voxels, axis=:z, side=:positive,
                        seed=1, ice=ice_permittivity())

Deposit a prescribed number of ice voxels onto an existing snow shape. Inspired
by [Leinonen and Szyrmer (2015)](https://doi.org/10.1002/2015EA000102),
this simplified ballistic model uses one incoming direction, with no
penetration or tumbling. Each deposited voxel touches the outermost cell of a
uniformly sampled projected column. `side` is `:positive` or `:negative`.
The returned geometry and `metadata[:rime_fraction]` use equal-density ice.
"""
function rimed_snow_particle(shape::AbstractParticleShape; dx::Real,
        rime_voxels::Integer, axis::Symbol=:z, side::Symbol=:positive,
        seed::Integer=1, ice=ice_permittivity())
    n = Int(rime_voxels)
    n >= 0 || throw(ArgumentError("rime_voxels must be non-negative"))
    a = findfirst(==(axis), (:x, :y, :z))
    isnothing(a) && throw(ArgumentError("axis must be :x, :y, or :z"))
    side in (:positive, :negative) ||
        throw(ArgumentError("side must be :positive or :negative"))
    direction = side === :positive ? 1 : -1
    b, c = mod1(a + 1, 3), mod1(a + 2, 3)
    lattice = _as_lattice(shape, dx)
    occupied = copy(lattice.cells)
    front = Dict{NTuple{2,Int},Int}()
    for cell in occupied
        col = (cell[b], cell[c])
        current = get(front, col, cell[a])
        front[col] = direction > 0 ? max(current, cell[a]) : min(current, cell[a])
    end
    columns = sort!(collect(keys(front)))
    state = _precipitation_seed(seed)
    for _ in 1:n
        state, u = _lcg_u01(state)
        col = columns[floor(Int, u * length(columns)) + 1]
        k = Base.Checked.checked_add(front[col], direction)
        front[col] = k
        push!(occupied, ntuple(i -> i == a ? k : i == b ? col[1] : col[2], 3))
    end
    rimed = LatticeShape(occupied; lattice.dx, lattice.origin)
    return Particle(rimed, HomogeneousMedium(ice); metadata=Dict(
        :model => :directional_rime, :seed => Int(seed), :rime_voxels => n,
        :rime_fraction => n / length(occupied), :axis => axis, :side => side))
end

"""
    melting_hail_particle(dry_radius; melt_fraction, rho_ice=917, rho_water=1000,
                          ice=ice_permittivity(), water=water_permittivity())

Build a concentric spherical ice-core/water-shell benchmark inspired by
[Ryzhkov et al. (2011)](https://doi.org/10.1175/2010JAMC2363.1).
`melt_fraction` is liquid-water mass fraction. The ice core has radius
`dry_radius*cbrt(1-f)` and the outer sphere has radius
`dry_radius*cbrt(1-f + f*rho_ice/rho_water)`. Mass is conserved, with no
water shedding. Use metres and kg/m^3 for SI mass. At either endpoint
the result is homogeneous.
"""
function melting_hail_particle(dry_radius::Real; melt_fraction::Real,
        rho_ice::Real=917.0, rho_water::Real=1000.0,
        ice=ice_permittivity(), water=water_permittivity())
    r0, ri, rw = Float64(dry_radius), Float64(rho_ice), Float64(rho_water)
    all(x -> isfinite(x) && x > 0, (r0, ri, rw)) ||
        throw(ArgumentError("dry_radius and densities must be finite and positive"))
    0 <= melt_fraction <= 1 || throw(ArgumentError("melt_fraction must be in [0, 1]"))
    f = Float64(melt_fraction)
    rc = r0 * cbrt(1 - f)
    r = r0 * cbrt(1 - f + f * (ri / rw))
    medium = if f == 0
        HomogeneousMedium(ice)
    elseif f == 1
        HomogeneousMedium(water)
    else
        CoreShellMedium(ice, water; core_radius=rc)
    end
    return Particle(Sphere(r), medium; metadata=Dict(:model => :water_coated_hail,
        :melt_mass_fraction => f, :dry_radius => r0, :ice_core_radius => rc))
end
