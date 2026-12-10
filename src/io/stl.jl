function _face_normal(mesh, face)
    p1, p2, p3 = (mesh.vertices[i] for i in face)
    u = _sub3(p2, p1)
    v = _sub3(p3, p1)
    return _normalize3((
        u[2] * v[3] - u[3] * v[2],
        u[3] * v[1] - u[1] * v[3],
        u[1] * v[2] - u[2] * v[1],
    ))
end

"""
    export_stl(path, shape_or_mesh; resolution=:medium)

Write an ASCII STL surface mesh.
"""
function export_stl(path::AbstractString, mesh::SurfaceMesh)
    _ensure_parent(path)
    open(path, "w") do io
        println(io, "solid ParticleModels")
        for face in mesh.faces
            n = _face_normal(mesh, face)
            println(io, "  facet normal $(n[1]) $(n[2]) $(n[3])")
            println(io, "    outer loop")
            for i in face
                v = mesh.vertices[i]
                println(io, "      vertex $(v[1]) $(v[2]) $(v[3])")
            end
            println(io, "    endloop")
            println(io, "  endfacet")
        end
        println(io, "endsolid ParticleModels")
    end
    return path
end

export_stl(path::AbstractString, shape::AbstractParticleShape; resolution=:medium) =
    export_stl(path, to_mesh(shape; resolution=resolution))
