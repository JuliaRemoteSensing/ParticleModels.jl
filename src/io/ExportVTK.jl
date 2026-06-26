"""
    export_vtk(path, shape_or_mesh; resolution=:medium)

Write a legacy ASCII VTK `POLYDATA` triangle mesh.
"""
function export_vtk(path::AbstractString, mesh::SurfaceMesh)
    _ensure_parent(path)
    open(path, "w") do io
        println(io, "# vtk DataFile Version 3.0")
        println(io, "ParticleModels mesh")
        println(io, "ASCII")
        println(io, "DATASET POLYDATA")
        println(io, "POINTS $(length(mesh.vertices)) float")
        for v in mesh.vertices
            println(io, "$(v[1]) $(v[2]) $(v[3])")
        end
        println(io, "POLYGONS $(length(mesh.faces)) $(4 * length(mesh.faces))")
        for f in mesh.faces
            println(io, "3 $(f[1] - 1) $(f[2] - 1) $(f[3] - 1)")
        end
    end
    return path
end

export_vtk(path::AbstractString, shape::AbstractParticleShape; resolution=:medium) =
    export_vtk(path, to_mesh(shape; resolution=resolution))
