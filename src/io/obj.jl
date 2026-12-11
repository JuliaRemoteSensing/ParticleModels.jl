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

"""
    import_obj(path::AbstractString) -> SurfaceMesh

Read a Wavefront `.obj` mesh from `path` into a `SurfaceMesh` (fan-triangulating
any polygonal `k`-gon faces with `k > 3`).
"""
function import_obj(path::AbstractString)
    verts = Point3[]
    faces = NTuple{3, Int}[]
    open(path, "r") do io
        for raw_line in eachline(io)
            line = strip(first(split(raw_line, '#'; limit=2)))
            isempty(line) && continue
            toks = split(line)
            if toks[1] == "v" && length(toks) >= 4
                push!(verts, (parse(Float64, toks[2]), parse(Float64, toks[3]), parse(Float64, toks[4])))
            elseif toks[1] == "f" && length(toks) >= 4
                nv = length(verts)
                idxs = Int[]
                for tok in @view toks[2:end]
                    idx = parse(Int, first(split(tok, '/')))
                    push!(idxs, idx < 0 ? nv + 1 + idx : idx)
                end
                for k in 2:(length(idxs) - 1)
                    push!(faces, (idxs[1], idxs[k], idxs[k + 1]))
                end
            end
        end
    end
    return SurfaceMesh(verts, faces)
end
