@testset "mesh exports" begin
    temp = mktempdir()
    shape = Sphere(1.0)
    obj = export_obj(joinpath(temp, "sphere.obj"), shape; resolution=:low)
    stl = export_stl(joinpath(temp, "sphere.stl"), shape; resolution=:low)
    vtk = export_vtk(joinpath(temp, "sphere.vtk"), shape; resolution=:low)

    @test isfile(obj)
    @test isfile(stl)
    @test isfile(vtk)
    @test filesize(obj) > 0
    @test filesize(stl) > 0
    @test filesize(vtk) > 0

    # Wavefront .obj round-trip + k-gon fan triangulation + negative indices + inline `#` comments
    m_orig = to_mesh(shape; resolution=:low)
    m_rt = import_obj(obj)
    @test length(m_rt.vertices) == length(m_orig.vertices)
    @test length(m_rt.faces) == length(m_orig.faces)

    quad_obj = joinpath(temp, "quad_inline.obj")
    open(quad_obj, "w") do io
        println(io, "# test quad with inline comments and negative indices")
        println(io, "v 0.0 0.0 0.0 # v1")
        println(io, "v 1.0 0.0 0.0 # v2")
        println(io, "v 1.0 1.0 0.0 # v3")
        println(io, "v 0.0 1.0 0.0 # v4")
        println(io, "f -4/1/1 -3/2/1 -2/3/1 -1/4/1 # quad face")
    end
    m_q = import_obj(quad_obj)
    @test length(m_q.vertices) == 4
    @test m_q.faces == [(1, 2, 3), (1, 3, 4)]
end
