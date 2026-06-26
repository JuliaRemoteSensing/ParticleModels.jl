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
