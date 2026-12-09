# ── IGOM / Physical-Optics / Ray-Tracing Surface Mesh Adapter ────────────────

"""
    OpticalSurfaceMesh

Oriented closed triangular surface mesh with precomputed per-face outward unit
normals, areas, centroids, divergence-theorem volume, and relative refractive
index for Improved Geometric Optics Method (IGOM), Physical Geometric Optics
Hybrid (PGOH), and Monte-Carlo ray-tracing solvers.
"""
struct OpticalSurfaceMesh
    vertices::Vector{Point3}
    faces::Vector{NTuple{3,Int}}
    face_normals::Vector{Point3}
    face_areas::Vector{Float64}
    face_centroids::Vector{Point3}
    refractive_index::ComplexF64
    volume::Float64
    surface_area::Float64
end

"""
    to_igom_mesh(particle::Particle; resolution=:medium, frequency=0.0,
                 temperature=293.15, epsilon_medium=1.0+0im,
                 passive=true) -> OpticalSurfaceMesh

Build an outward-oriented [`OpticalSurfaceMesh`](@ref) for `particle`. Any
inverted mesh orientation (negative signed volume) is automatically flipped so
every face normal points outward and the divergence-theorem volume is positive.
Refractive index uses the passive ``e^{-i\\omega t}`` convention
(``\\operatorname{Im}(m) \\ge 0``) when `passive=true`.
"""
function to_igom_mesh(particle::Particle; resolution=:medium, frequency::Real=0.0,
        temperature::Real=293.15, epsilon_medium::Number=1.0 + 0im,
        passive::Bool=true)
    mesh = to_mesh(particle.shape; resolution=resolution)
    verts = copy(mesh.vertices)
    faces = copy(mesh.faces)
    nf = length(faces)

    normals = Vector{Point3}(undef, nf)
    areas = Vector{Float64}(undef, nf)
    centroids = Vector{Point3}(undef, nf)

    signed_vol6 = 0.0
    total_area = 0.0
    @inbounds for i in 1:nf
        f = faces[i]
        v1, v2, v3 = verts[f[1]], verts[f[2]], verts[f[3]]
        e1 = _sub3(v2, v1)
        e2 = _sub3(v3, v1)
        # Cross product e1 × e2
        cx = e1[2] * e2[3] - e1[3] * e2[2]
        cy = e1[3] * e2[1] - e1[1] * e2[3]
        cz = e1[1] * e2[2] - e1[2] * e2[1]
        nrm = sqrt(cx * cx + cy * cy + cz * cz)
        area = 0.5 * nrm
        areas[i] = area
        total_area += area
        normals[i] = nrm > 0.0 ? (cx / nrm, cy / nrm, cz / nrm) : (0.0, 0.0, 1.0)
        centroids[i] = ((v1[1] + v2[1] + v3[1]) / 3.0,
                        (v1[2] + v2[2] + v3[2]) / 3.0,
                        (v1[3] + v2[3] + v3[3]) / 3.0)
        # v1 · (v2 × v3) = 6 * signed tetrahedron volume
        signed_vol6 += v1[1] * (v2[2] * v3[3] - v2[3] * v3[2]) +
                       v1[2] * (v2[3] * v3[1] - v2[1] * v3[3]) +
                       v1[3] * (v2[1] * v3[2] - v2[2] * v3[1])
    end

    # Ensure consistent outward winding if signed volume is negative
    if signed_vol6 < 0.0
        @inbounds for i in 1:nf
            f = faces[i]
            faces[i] = (f[1], f[3], f[2])
            n = normals[i]
            normals[i] = (-n[1], -n[2], -n[3])
        end
        signed_vol6 = -signed_vol6
    end

    eps_p = epsilon_at(particle.medium, 0.0, 0.0, 0.0, frequency, temperature)
    m = epsilon_to_refractive_index(ComplexF64(eps_p) / ComplexF64(epsilon_medium))
    m_out = passive ? complex(real(m), abs(imag(m))) : m

    return OpticalSurfaceMesh(verts, faces, normals, areas, centroids,
        m_out, signed_vol6 / 6.0, total_area)
end
