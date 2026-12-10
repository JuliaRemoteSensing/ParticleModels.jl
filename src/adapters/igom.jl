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

function _interior_sample_point(shape::AbstractParticleShape,
        centroids::Vector{Point3}, normals::Vector{Point3}, areas::Vector{Float64})
    contains(shape, 0.0, 0.0, 0.0) && return (0.0, 0.0, 0.0)
    # Try area-weighted surface centroid (works for translated convex shapes)
    total_a = sum(areas)
    if total_a > 0.0
        cx = sum(areas[i] * centroids[i][1] for i in eachindex(areas)) / total_a
        cy = sum(areas[i] * centroids[i][2] for i in eachindex(areas)) / total_a
        cz = sum(areas[i] * centroids[i][3] for i in eachindex(areas)) / total_a
        contains(shape, cx, cy, cz) && return (cx, cy, cz)
    end
    # Step slightly inward along the outward normal from the largest face
    if !isempty(areas)
        idx = argmax(areas)
        step = 1e-4 * sqrt(areas[idx])
        c = centroids[idx]
        n = normals[idx]
        cand = (c[1] - step * n[1], c[2] - step * n[2], c[3] - step * n[3])
        contains(shape, cand...) && return cand
    end
    return (0.0, 0.0, 0.0)
end

"""
    to_igom_mesh(particle::Particle; resolution=:medium, frequency=0.0,
                 temperature=293.15, epsilon_medium=1.0+0im,
                 passive=true) -> OpticalSurfaceMesh

Build an outward-oriented [`OpticalSurfaceMesh`](@ref) for `particle`. Degenerate
zero-area pole triangles are removed, any inverted mesh winding (negative signed
volume) is automatically flipped so every face normal points outward, and the
medium refractive index is sampled at an interior point of the shape (using the
passive ``e^{-i\\omega t}`` convention ``\\operatorname{Im}(m) \\ge 0`` when
`passive=true`).
"""
function to_igom_mesh(particle::Particle; resolution=:medium, frequency::Real=0.0,
        temperature::Real=293.15, epsilon_medium::Number=1.0 + 0im,
        passive::Bool=true)
    eps_bg = ComplexF64(epsilon_medium)
    (isfinite(real(eps_bg)) && isfinite(imag(eps_bg)) && !iszero(eps_bg)) ||
        throw(ArgumentError("epsilon_medium must be finite and non-zero (got $epsilon_medium)"))
    mesh = to_mesh(particle.shape; resolution=resolution)
    verts = copy(mesh.vertices)
    raw_faces = mesh.faces
    nf_raw = length(raw_faces)

    # First pass: compute raw face areas to establish degenerate-triangle cutoff
    raw_areas = Vector{Float64}(undef, nf_raw)
    max_area = 0.0
    @inbounds for i in 1:nf_raw
        f = raw_faces[i]
        v1, v2, v3 = verts[f[1]], verts[f[2]], verts[f[3]]
        e1 = _sub3(v2, v1)
        e2 = _sub3(v3, v1)
        cx = e1[2] * e2[3] - e1[3] * e2[2]
        cy = e1[3] * e2[1] - e1[1] * e2[3]
        cz = e1[1] * e2[2] - e1[2] * e2[1]
        a = 0.5 * sqrt(cx * cx + cy * cy + cz * cz)
        raw_areas[i] = a
        a > max_area && (max_area = a)
    end
    area_tol = max(1e-30, 1e-12 * max_area)

    faces = NTuple{3,Int}[]
    normals = Point3[]
    areas = Float64[]
    centroids = Point3[]
    sizehint!(faces, nf_raw)
    sizehint!(normals, nf_raw)
    sizehint!(areas, nf_raw)
    sizehint!(centroids, nf_raw)

    signed_vol6 = 0.0
    total_area = 0.0
    @inbounds for i in 1:nf_raw
        area = raw_areas[i]
        area > area_tol || continue
        f = raw_faces[i]
        v1, v2, v3 = verts[f[1]], verts[f[2]], verts[f[3]]
        e1 = _sub3(v2, v1)
        e2 = _sub3(v3, v1)
        cx = e1[2] * e2[3] - e1[3] * e2[2]
        cy = e1[3] * e2[1] - e1[1] * e2[3]
        cz = e1[1] * e2[2] - e1[2] * e2[1]
        nrm = 2.0 * area
        push!(faces, f)
        push!(areas, area)
        total_area += area
        push!(normals, (cx / nrm, cy / nrm, cz / nrm))
        push!(centroids, ((v1[1] + v2[1] + v3[1]) / 3.0,
                          (v1[2] + v2[2] + v3[2]) / 3.0,
                          (v1[3] + v2[3] + v3[3]) / 3.0))
        signed_vol6 += v1[1] * (v2[2] * v3[3] - v2[3] * v3[2]) +
                       v1[2] * (v2[3] * v3[1] - v2[1] * v3[3]) +
                       v1[3] * (v2[1] * v3[2] - v2[2] * v3[1])
    end

    if signed_vol6 < 0.0
        @inbounds for i in eachindex(faces)
            f = faces[i]
            faces[i] = (f[1], f[3], f[2])
            n = normals[i]
            normals[i] = (-n[1], -n[2], -n[3])
        end
        signed_vol6 = -signed_vol6
    end

    pt = _interior_sample_point(particle.shape, centroids, normals, areas)
    eps_p = epsilon_at(particle.medium, pt[1], pt[2], pt[3], frequency, temperature)
    m = epsilon_to_refractive_index(ComplexF64(eps_p) / eps_bg)
    m_out = passive ? complex(real(m), abs(imag(m))) : m

    return OpticalSurfaceMesh(verts, faces, normals, areas, centroids,
        m_out, signed_vol6 / 6.0, total_area)
end
