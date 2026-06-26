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
end
