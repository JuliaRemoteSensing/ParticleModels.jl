function _ensure_parent(path)
    dir = dirname(path)
    isempty(dir) || mkpath(dir)
    return path
end

"""
    export_obj(path, shape_or_mesh; resolution=:medium)

Write a triangle mesh to Wavefront OBJ.
"""
function export_obj(path::AbstractString, mesh::SurfaceMesh)
    _ensure_parent(path)
    open(path, "w") do io
        println(io, "# ParticleModels.jl OBJ")
        for v in mesh.vertices
            println(io, "v $(v[1]) $(v[2]) $(v[3])")
        end
        for f in mesh.faces
            println(io, "f $(f[1]) $(f[2]) $(f[3])")
        end
    end
    return path
end

export_obj(path::AbstractString, shape::AbstractParticleShape; resolution=:medium) =
    export_obj(path, to_mesh(shape; resolution=resolution))

# Ear-clipping triangulation of a simple planar polygon (handles both convex and concave polygons!).
function _obj_ear_clip(verts::Vector{Point3}, idxs::Vector{Int}, path::AbstractString, lineno::Int)
    clean = Int[]
    for idx in idxs
        if isempty(clean) || clean[end] != idx
            push!(clean, idx)
        end
    end
    if length(clean) >= 2 && clean[1] == clean[end]
        pop!(clean)
    end
    nf = length(clean)
    nf >= 3 || throw(ArgumentError("$path:$lineno: degenerate face with fewer than 3 distinct vertices"))
    nf == 3 && return NTuple{3, Int}[(clean[1], clean[2], clean[3])]

    # Newell normal of the polygon
    nx = 0.0; ny = 0.0; nz = 0.0
    for i in 1:nf
        p1 = verts[clean[i]]; p2 = verts[clean[mod1(i + 1, nf)]]
        nx += (p1[2] - p2[2]) * (p1[3] + p2[3])
        ny += (p1[3] - p2[3]) * (p1[1] + p2[1])
        nz += (p1[1] - p2[1]) * (p1[2] + p2[2])
    end
    nlen = hypot(nx, ny, nz)
    nlen > 1e-14 || throw(ArgumentError("$path:$lineno: degenerate zero-area polygonal face"))
    n̂ = (nx / nlen, ny / nlen, nz / nlen)

    # First non-zero edge projected into polygon plane for orthonormal 2D basis (û, v̂)
    û = (0.0, 0.0, 0.0)
    for i in 1:nf
        a = verts[clean[i]]; b = verts[clean[mod1(i + 1, nf)]]
        e = (b[1] - a[1], b[2] - a[2], b[3] - a[3])
        d = e[1] * n̂[1] + e[2] * n̂[2] + e[3] * n̂[3]
        ep = (e[1] - d * n̂[1], e[2] - d * n̂[2], e[3] - d * n̂[3])
        el = hypot(ep[1], ep[2], ep[3])
        if el > 1e-12
            û = (ep[1] / el, ep[2] / el, ep[3] / el); break
        end
    end
    v̂ = (n̂[2] * û[3] - n̂[3] * û[2],
         n̂[3] * û[1] - n̂[1] * û[3],
         n̂[1] * û[2] - n̂[2] * û[1])
    p0 = verts[clean[1]]
    pts2d = [(
        (verts[idx][1] - p0[1]) * û[1] + (verts[idx][2] - p0[2]) * û[2] + (verts[idx][3] - p0[3]) * û[3],
        (verts[idx][1] - p0[1]) * v̂[1] + (verts[idx][2] - p0[2]) * v̂[2] + (verts[idx][3] - p0[3]) * v̂[3],
    ) for idx in clean]

    @inline cross2(a, b, c) = (b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1])
    @inline function pt_in_tri(p, a, b, c)
        c1 = cross2(a, b, p); c2 = cross2(b, c, p); c3 = cross2(c, a, p)
        return c1 >= -1e-12 && c2 >= -1e-12 && c3 >= -1e-12
    end

    rem = collect(1:nf)
    tris = NTuple{3, Int}[]
    sizehint!(tris, nf - 2)
    guard = 0
    while length(rem) > 3 && guard < nf * nf + 16
        guard += 1
        clipped = false
        m_rem = length(rem)
        for k in 1:m_rem
            ip = rem[mod1(k - 1, m_rem)]; ic = rem[k]; inx = rem[mod1(k + 1, m_rem)]
            a, b, c = pts2d[ip], pts2d[ic], pts2d[inx]
            cross2(a, b, c) > 1e-14 || continue
            any_in = false
            for j in rem
                (j == ip || j == ic || j == inx) && continue
                if pt_in_tri(pts2d[j], a, b, c)
                    any_in = true; break
                end
            end
            if !any_in
                push!(tris, (clean[ip], clean[ic], clean[inx]))
                deleteat!(rem, k)
                clipped = true; break
            end
        end
        if !clipped
            for k in 2:(length(rem) - 1)
                push!(tris, (clean[rem[1]], clean[rem[k]], clean[rem[k + 1]]))
            end
            empty!(rem)
            break
        end
    end
    if length(rem) == 3
        push!(tris, (clean[rem[1]], clean[rem[2]], clean[rem[3]]))
    end
    return tris
end

"""
    import_obj(path::AbstractString) -> SurfaceMesh

Read a Wavefront `.obj` mesh from `path` into a `SurfaceMesh`. Supports
triangles and arbitrary simple planar `k`-gon faces (triangulated via 2D
ear-clipping so both convex and concave polygons are handled accurately),
negative relative indices, `v/vt/vn` face tuples, and inline `#` comments.
Throws `ArgumentError` on malformed records, non-finite coordinates, out-of-bounds
vertex indices, or meshes with no faces.
"""
function import_obj(path::AbstractString)
    verts = Point3[]
    faces = NTuple{3, Int}[]
    open(path, "r") do io
        for (lineno, raw_line) in enumerate(eachline(io))
            line = strip(first(split(raw_line, '#'; limit=2)))
            isempty(line) && continue
            toks = split(line)
            if toks[1] == "v"
                length(toks) >= 4 ||
                    throw(ArgumentError("$path:$lineno: vertex record requires 3 coordinates"))
                x = parse(Float64, toks[2])
                y = parse(Float64, toks[3])
                z = parse(Float64, toks[4])
                (isfinite(x) && isfinite(y) && isfinite(z)) ||
                    throw(ArgumentError("$path:$lineno: non-finite vertex coordinate"))
                push!(verts, (x, y, z))
            elseif toks[1] == "f"
                length(toks) >= 4 ||
                    throw(ArgumentError("$path:$lineno: face record requires at least 3 vertices"))
                nv = length(verts)
                idxs = Int[]
                for tok in @view toks[2:end]
                    raw_idx = parse(Int, first(split(tok, '/')))
                    raw_idx == 0 &&
                        throw(ArgumentError("$path:$lineno: OBJ vertex index 0 is invalid"))
                    idx = if raw_idx < 0
                        (-nv <= raw_idx) ||
                            throw(ArgumentError("$path:$lineno: negative vertex index $raw_idx out of bounds for $nv vertices"))
                        nv + 1 + raw_idx
                    else
                        (raw_idx <= nv) ||
                            throw(ArgumentError("$path:$lineno: vertex index $raw_idx out of bounds for $nv vertices"))
                        raw_idx
                    end
                    push!(idxs, idx)
                end
                append!(faces, _obj_ear_clip(verts, idxs, path, lineno))
            end
        end
    end
    (!isempty(verts) && !isempty(faces)) ||
        throw(ArgumentError("$path: OBJ file contains no valid surface mesh faces"))
    return SurfaceMesh(verts, faces)
end
