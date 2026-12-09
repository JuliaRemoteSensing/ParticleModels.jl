# ── FDTD Structured Grid Adapter (Meep / gprMax / Yee FDTD) ──────────────────

const _EPSILON_0_SI = 8.854187817e-12

"""
    FDTDGrid

Structured 3D Cartesian material grid tailored for Finite-Difference Time-Domain
(FDTD) solvers (e.g., Meep, gprMax, Lumerical, Yee-grid solvers).

Fields:
- `x`, `y`, `z`: cell-center coordinate vectors
- `dx`: uniform grid spacing
- `origin`: physical coordinates of the lower corner of voxel `(1, 1, 1)`
- `mask`: `BitArray{3}` occupancy mask (`true` inside the particle)
- `eps_real`: relative permittivity real part ``\\varepsilon'``
- `eps_imag`: non-negative loss factor ``\\varepsilon'' = |\\operatorname{Im}(\\varepsilon)|``
- `sigma`: equivalent electric conductivity ``\\sigma = 2\\pi f \\varepsilon_0 \\varepsilon''`` in S/m
- `material_ids`: `Array{Int,3}` material domain index (`0` = background, `1..M` = distinct particle media)
- `materials`: deduplicated complex permittivities corresponding to `material_ids`
"""
struct FDTDGrid
    x::Vector{Float64}
    y::Vector{Float64}
    z::Vector{Float64}
    dx::Float64
    origin::Point3
    mask::BitArray{3}
    eps_real::Array{Float64,3}
    eps_imag::Array{Float64,3}
    sigma::Array{Float64,3}
    material_ids::Array{Int,3}
    materials::Vector{ComplexF64}
end

"""
    to_fdtd_grid(particle::Particle; dx, frequency=0.0, temperature=293.15,
                 epsilon_background=1.0+0im, padding=0.0, material_tol=1e-9) -> FDTDGrid

Voxelize `particle` into an [`FDTDGrid`](@ref) providing real permittivity
`eps_real`, non-negative loss factor `eps_imag`, equivalent SI conductivity
`sigma = 2π * frequency * ε₀ * eps_imag` (S/m), and deduplicated `material_ids`.
"""
function to_fdtd_grid(particle::Particle; dx::Real, frequency::Real=0.0,
        temperature::Real=293.15, epsilon_background::Number=1.0 + 0im,
        padding::Real=0.0, material_tol::Real=1e-9)
    f = Float64(frequency)
    (isfinite(f) && f >= 0.0) || throw(ArgumentError("frequency must be finite and non-negative"))
    tol = _require_positive("material_tol", material_tol)
    eps_bg = ComplexF64(epsilon_background)
    grid = voxelize(particle; dx=dx, frequency=f, temperature=temperature, padding=padding)

    sz = size(grid.mask)
    eps_re = fill(real(eps_bg), sz)
    eps_im = fill(abs(imag(eps_bg)), sz)
    sigma = fill(2π * f * _EPSILON_0_SI * abs(imag(eps_bg)), sz)
    mat_ids = zeros(Int, sz)
    key_to_id = Dict{Tuple{Int64,Int64},Int}()
    materials = ComplexF64[]
    omega_eps0 = 2π * f * _EPSILON_0_SI

    @inbounds for ix in eachindex(grid.x), iy in eachindex(grid.y), iz in eachindex(grid.z)
        grid.mask[ix, iy, iz] || continue
        e = grid.epsilon[ix, iy, iz]
        re_e = real(e)
        im_e = abs(imag(e))
        eps_re[ix, iy, iz] = re_e
        eps_im[ix, iy, iz] = im_e
        sigma[ix, iy, iz] = omega_eps0 * im_e
        key = _quantize_eps_key(e, tol)
        mid = get(key_to_id, key, 0)
        if mid == 0
            push!(materials, e)
            mid = length(materials)
            key_to_id[key] = mid
        end
        mat_ids[ix, iy, iz] = mid
    end
    return FDTDGrid(grid.x, grid.y, grid.z, grid.dx, grid.origin, grid.mask,
        eps_re, eps_im, sigma, mat_ids, materials)
end
