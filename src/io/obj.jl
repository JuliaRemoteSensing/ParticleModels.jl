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

# Scale-invariant 2D ear-clipping triangulation of a simple planar polygon
# (handles both convex and concave polygons at arbitrary physical length scales,
# e.g. nanometer aerosols to meter-scale objects).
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

    # Shift to first vertex and normalize by maximum edge/vertex span so all predicates are scale-invariant!
    p0 = verts[clean[1]]
    scale = 0.0
    for idx in clean
        p = verts[idx]
        d = hypot(p[1] - p0[1], p[2] - p0[2], p[3] - p0[3])
        d > scale && (scale = d)
    end
    scale > 0.0 || throw(ArgumentError("$path:$lineno: degenerate zero-area polygonal face"))
    inv_s = inv(scale)
    qpts = [((verts[idx][1] - p0[1]) * inv_s,
             (verts[idx][2] - p0[2]) * inv_s,
             (verts[idx][3] - p0[3]) * inv_s) for idx in clean]

    # Newell normal of normalized O(1) polygon
    nx = 0.0; ny = 0.0; nz = 0.0
    for i in 1:nf
        p1 = qpts[i]; p2 = qpts[mod1(i + 1, nf)]
        nx += (p1[2] - p2[2]) * (p1[3] + p2[3])
        ny += (p1[3] - p2[3]) * (p1[1] + p2[1])
        nz += (p1[1] - p2[1]) * (p1[2] + p2[2])
    end
    nlen = hypot(nx, ny, nz)
    nlen > 1e-12 || throw(ArgumentError("$path:$lineno: degenerate zero-area polygonal face"))
    n̂ = (nx / nlen, ny / nlen, nz / nlen)

    # First non-zero normalized edge projected into polygon plane for orthonormal 2D basis (û, v̂)
    û = (0.0, 0.0, 0.0)
    for i in 1:nf
        a = qpts[i]; b = qpts[mod1(i + 1, nf)]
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
    pts2d = [(q[1] * û[1] + q[2] * û[2] + q[3] * û[3],
              q[1] * v̂[1] + q[2] * v̂[2] + q[3] * v̂[3]) for q in qpts]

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
            cross2(a, b, c) > 1e-12 || continue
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
            # Allow stripping strictly collinear intermediate vertices only if polygon remains simple
            stripped = false
            for k in 1:length(rem)
                ip = rem[mod1(k - 1, length(rem))]; ic = rem[k]; inx = rem[mod1(k + 1, length(rem))]
                if abs(cross2(pts2d[ip], pts2d[ic], pts2d[inx])) <= 1e-12
                    deleteat!(rem, k); stripped = true; break
                end
            end
            stripped || throw(ArgumentError("$path:$lineno: cannot triangulate non-simple or self-intersecting polygonal face"))
        end
    end
    if length(rem) == 3
        a, b, c = pts2d[rem[1]], pts2d[rem[2]], pts2d[rem[3]]
        cross2(a, b, c) > 1e-12 ||
            throw(ArgumentError("$path:$lineno: remaining triangle after ear-clipping is degenerate or reversed"))
        push!(tris, (clean[rem[1]], clean[rem[2]], clean[rem[3]]))
    end
    return tris
end

@inline function _obj_parse_float(tok::AbstractString, path::AbstractString, lineno::Int)
    v = tryparse(Float64, tok)
    (v !== nothing && isfinite(v)) ||
        throw(ArgumentError("$path:$lineno: invalid or non-finite vertex coordinate '$tok'"))
    return v
end

@inline function _obj_parse_int(tok::AbstractString, path::AbstractString, lineno::Int)
    v = tryparse(Int, tok)
    v === nothing &&
        throw(ArgumentError("$path:$lineno: invalid integer vertex index '$tok'"))
    return v
end

"""
    import_obj(path::AbstractString) -> SurfaceMesh

Read a Wavefront `.obj` mesh from `path` into a `SurfaceMesh`. Supports
triangles and arbitrary simple planar `k`-gon faces (triangulated via
scale-invariant 2D ear-clipping so both convex and concave polygons are handled
accurately at any physical scale), negative relative indices, `v/vt/vn` face
tuples, and inline `#` comments. Throws `ArgumentError` with `path:line`
context on malformed records, invalid numbers/indices, non-simple polygons, or
meshes with no faces.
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
                x = _obj_parse_float(toks[2], path, lineno)
                y = _obj_parse_float(toks[3], path, lineno)
                z = _obj_parse_float(toks[4], path, lineno)
                push!(verts, (x, y, z))
            elseif toks[1] == "f"
                length(toks) >= 4 ||
                    throw(ArgumentError("$path:$lineno: face record requires at least 3 vertices"))
                nv = length(verts)
                idxs = Int[]
                for tok in @view toks[2:end]
                    raw_idx = _obj_parse_int(first(split(tok, '/')), path, lineno)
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
