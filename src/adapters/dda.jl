# ── DDA Adapters (ADDA & DDSCAT Dipole-Array Export) ─────────────────────────

"""
    DDADipoleModel

Discretized dipole array for Discrete Dipole Approximation (DDA) solvers such
as ADDA and DDSCAT.

Fields:
- `indices`: integer dipole lattice coordinates `(ix, iy, iz)`
- `material_ids`: 1-based material domain index per dipole (`1..length(refractive_indices)`)
- `refractive_indices`: deduplicated complex relative refractive indices (`Im(m) >= 0` when `passive=true`)
- `dx`: dipole lattice spacing
- `origin`: physical coordinates of lattice origin
"""
struct DDADipoleModel
    indices::Vector{NTuple{3,Int}}
    material_ids::Vector{Int}
    refractive_indices::Vector{ComplexF64}
    dx::Float64
    origin::Point3
end

# Overflow-safe material deduplication (works for metallic |ε| > 1e20 and tiny tolerances)
function _find_or_add_material!(mats::Vector{ComplexF64}, val::ComplexF64, tol::Float64)
    (isfinite(real(val)) && isfinite(imag(val))) ||
        throw(ArgumentError("material permittivity/refractive index must be finite (got $val)"))
    @inbounds for i in eachindex(mats)
        ref = mats[i]
        scale = max(1.0, abs(val), abs(ref))
        if abs(val - ref) <= tol * scale
            return i
        end
    end
    push!(mats, val)
    return length(mats)
end

"""
    to_dda_dipoles(particle::Particle; dx, frequency=0.0, temperature=293.15,
                   epsilon_medium=1.0+0im, padding=0.0, material_tol=1e-9,
                   passive=true) -> DDADipoleModel

Voxelize `particle` at dipole spacing `dx` and group occupied dipoles into
distinct material domains (within relative tolerance `material_tol`). Refractive
indices are normalized to the passive ``e^{-i\\omega t}`` convention
(``\\operatorname{Im}(m) \\ge 0``) by default.
"""
function to_dda_dipoles(particle::Particle; dx::Real, frequency::Real=0.0,
        temperature::Real=293.15, epsilon_medium::Number=1.0 + 0im,
        padding::Real=0.0, material_tol::Real=1e-9, passive::Bool=true)
    tol = _require_positive("material_tol", material_tol)
    eps_bg = ComplexF64(epsilon_medium)
    (isfinite(real(eps_bg)) && isfinite(imag(eps_bg)) && !iszero(eps_bg)) ||
        throw(ArgumentError("epsilon_medium must be finite and non-zero (got $epsilon_medium)"))
    grid = voxelize(particle; dx=dx, frequency=frequency,
        temperature=temperature, padding=padding)

    indices = NTuple{3,Int}[]
    mat_ids = Int[]
    eps_domains = ComplexF64[]
    ref_indices = ComplexF64[]

    @inbounds for ix in eachindex(grid.x), iy in eachindex(grid.y), iz in eachindex(grid.z)
        grid.mask[ix, iy, iz] || continue
        eps_rel = grid.epsilon[ix, iy, iz] / eps_bg
        n_before = length(eps_domains)
        mid = _find_or_add_material!(eps_domains, eps_rel, tol)
        if length(eps_domains) > n_before
            m = epsilon_to_refractive_index(eps_rel)
            push!(ref_indices, passive ? complex(real(m), abs(imag(m))) : m)
        end
        push!(indices, (ix - 1, iy - 1, iz - 1))
        push!(mat_ids, mid)
    end
    isempty(indices) &&
        throw(ArgumentError("voxelization produced zero occupied dipoles; reduce dx"))
    return DDADipoleModel(indices, mat_ids, ref_indices, grid.dx, grid.origin)
end

"""
    export_adda(path, model::DDADipoleModel) -> DDADipoleModel
    export_adda(path, particle::Particle; dx, frequency=0.0, temperature=293.15, ...) -> DDADipoleModel

Write a standard ADDA dipole shape file (`adda -shape read <path>`). Uses
3-column `ix iy iz` format for single-material particles and ADDA's
`Nmat=<M>` 4-column `ix iy iz mat_id` format for multi-material particles.
"""
function export_adda(path::AbstractString, model::DDADipoleModel)
    nmat = length(model.refractive_indices)
    open(path, "w") do io
        if nmat > 1
            println(io, "Nmat=", nmat)
            @inbounds for i in eachindex(model.indices)
                ix, iy, iz = model.indices[i]
                println(io, ix, " ", iy, " ", iz, " ", model.material_ids[i])
            end
        else
            @inbounds for (ix, iy, iz) in model.indices
                println(io, ix, " ", iy, " ", iz)
            end
        end
    end
    return model
end

function export_adda(path::AbstractString, particle::Particle; kwargs...)
    return export_adda(path, to_dda_dipoles(particle; kwargs...))
end

"""
    export_ddscat(path, model::DDADipoleModel; description="ParticleModels.jl target") -> DDADipoleModel
    export_ddscat(path, particle::Particle; dx, frequency=0.0, temperature=293.15, ...) -> DDADipoleModel

Write a standard DDSCAT `shape.dat` (`FROM_FILE`) target file with 7-line header
and isotropic material indices `J IX IY IZ ICOMPX ICOMPY ICOMPZ`. Sets the
DDSCAT target-frame offset `X0 = -mean(indices)` so dipole coordinates
`x_TF(j) = (IX(j) + X0) * d` are centered at the origin.
"""
function export_ddscat(path::AbstractString, model::DDADipoleModel;
        description::AbstractString="ParticleModels.jl target")
    nat = length(model.indices)
    # DDSCAT convention: x_TF(j) = (IX(j) + X0) * d => X0 = -centroid centers target at origin
    x0 = (-sum(p[1] for p in model.indices) / nat,
          -sum(p[2] for p in model.indices) / nat,
          -sum(p[3] for p in model.indices) / nat)
    open(path, "w") do io
        println(io, description)
        println(io, " ", nat, " = NAT")
        println(io, " 1.000000 0.000000 0.000000 = A_1 vector")
        println(io, " 0.000000 1.000000 0.000000 = A_2 vector")
        println(io, " 1.000000 1.000000 1.000000 = lattice spacings (d_x,d_y,d_z)/d")
        println(io, " ", round(x0[1]; digits=6), " ", round(x0[2]; digits=6), " ",
            round(x0[3]; digits=6), " = lattice offset x0(1-3)")
        println(io, "     JA  IX  IY  IZ ICOMP(x,y,z)")
        @inbounds for j in 1:nat
            ix, iy, iz = model.indices[j]
            m = model.material_ids[j]
            println(io, " ", j, " ", ix, " ", iy, " ", iz, " ", m, " ", m, " ", m)
        end
    end
    return model
end

function export_ddscat(path::AbstractString, particle::Particle;
        description::AbstractString="ParticleModels.jl target", kwargs...)
    return export_ddscat(path, to_dda_dipoles(particle; kwargs...); description=description)
end
