"""
    VoxelGrid

Regular Cartesian voxel grid. `mask` marks occupied voxels and `epsilon`
stores relative permittivity values on the same grid.
"""
struct VoxelGrid
    x::Vector{Float64}
    y::Vector{Float64}
    z::Vector{Float64}
    mask::BitArray{3}
    epsilon::Array{ComplexF64,3}
    dx::Float64
    origin::Point3
end

function _axis_centers(lo, hi, dx, padding)
    start = floor((lo - padding) / dx) * dx + dx / 2
    stop = ceil((hi + padding) / dx) * dx - dx / 2
    return collect(start:dx:stop)
end

"""
    voxelize(shape; dx, padding=0.0)

Voxelize a shape into a regular Cartesian grid. The returned grid uses
`epsilon = 1` everywhere; use `voxelize(particle; ...)` to include media.
"""
function voxelize(shape::AbstractParticleShape; dx::Real, padding::Real=0.0)
    dx = _require_positive("dx", dx)
    padding = Float64(padding)
    padding >= 0 || throw(ArgumentError("padding must be non-negative"))
    lo, hi = bounding_box(shape)
    xs = _axis_centers(lo[1], hi[1], dx, padding)
    ys = _axis_centers(lo[2], hi[2], dx, padding)
    zs = _axis_centers(lo[3], hi[3], dx, padding)
    mask = falses(length(xs), length(ys), length(zs))
    eps = fill(ComplexF64(1 + 0im), size(mask))
    @inbounds for ix in eachindex(xs), iy in eachindex(ys), iz in eachindex(zs)
        mask[ix, iy, iz] = contains(shape, xs[ix], ys[iy], zs[iz])
    end
    origin = (first(xs) - dx / 2, first(ys) - dx / 2, first(zs) - dx / 2)
    return VoxelGrid(xs, ys, zs, mask, eps, dx, origin)
end

"""
    voxelize(particle; dx, frequency, temperature, padding=0.0)

Voxelize a particle and evaluate its medium permittivity on occupied voxels.
Outside voxels keep the background value `1 + 0im` and can be ignored by `mask`.
"""
function voxelize(particle::Particle; dx::Real, frequency::Real=0.0,
        temperature::Real=293.15, padding::Real=0.0)
    grid = voxelize(particle.shape; dx=dx, padding=padding)
    eps = copy(grid.epsilon)
    @inbounds for ix in eachindex(grid.x), iy in eachindex(grid.y), iz in eachindex(grid.z)
        if grid.mask[ix, iy, iz]
            eps[ix, iy, iz] = ComplexF64(epsilon_at(particle.medium,
                grid.x[ix], grid.y[iy], grid.z[iz], frequency, temperature))
        end
    end
    return VoxelGrid(grid.x, grid.y, grid.z, grid.mask, eps, grid.dx, grid.origin)
end

"""
    voxel_permittivity(particle::Particle; dx, frequency=0.0, temperature=293.15, padding=0.0)

Return the 3D `Array{ComplexF64,3}` permittivity field produced by [`voxelize`](@ref).
"""
voxel_permittivity(particle::Particle; kwargs...) =
    voxelize(particle; kwargs...).epsilon
