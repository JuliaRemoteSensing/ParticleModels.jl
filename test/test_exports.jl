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
    @test length(m_q.faces) == 2

    # Concave L-shaped polygon whose first vertex cannot see the whole interior (fan triangulation would fail!)
    # Vertices: (0,0), (2,0), (2,1), (1,1), (1,2), (0,2) -> exact area = 3.0, starting from vertex (2,0)
    l_obj = joinpath(temp, "concave_L.obj")
    open(l_obj, "w") do io
        println(io, "v 2.0 0.0 0.0")
        println(io, "v 2.0 1.0 0.0")
        println(io, "v 1.0 1.0 0.0")
        println(io, "v 1.0 2.0 0.0")
        println(io, "v 0.0 2.0 0.0")
        println(io, "v 0.0 0.0 0.0")
        println(io, "f 1 2 3 4 5 6")
    end
    m_l = import_obj(l_obj)
    @test length(m_l.faces) == 4
    areas_l = [begin
        a, b, c = m_l.vertices[i1], m_l.vertices[i2], m_l.vertices[i3]
        0.5 * ((b[1]-a[1])*(c[2]-a[2]) - (b[2]-a[2])*(c[1]-a[1]))
    end for (i1, i2, i3) in m_l.faces]
    @test all(>(0.0), areas_l)
    @test sum(areas_l) ≈ 3.0

    # Nanoscale aerosol square (side 1e-8) + nanoscale concave 6-gon (scale 1.25e-7)
    nano_sq = joinpath(temp, "nano_square.obj")
    s_nm = 1e-8
    open(nano_sq, "w") do io
        println(io, "v 0 0 0\nv $s_nm 0 0\nv $s_nm $s_nm 0\nv 0 $s_nm 0\nf 1 2 3 4")
    end
    m_nsq = import_obj(nano_sq)
    @test length(m_nsq.faces) == 2

    nano_conc = joinpath(temp, "nano_concave.obj")
    sc = 1.25e-7
    open(nano_conc, "w") do io
        for (x, y) in ((0,0),(8,4),(12,10),(16,14),(9,15),(0,12))
            println(io, "v $(x * sc) $(y * sc) 0.0")
        end
        println(io, "f 1 2 3 4 5 6")
    end
    m_nc = import_obj(nano_conc)
    @test length(m_nc.faces) == 4
    areas_nc = [begin
        a, b, c = m_nc.vertices[i1], m_nc.vertices[i2], m_nc.vertices[i3]
        0.5 * ((b[1]-a[1])*(c[2]-a[2]) - (b[2]-a[2])*(c[1]-a[1]))
    end for (i1, i2, i3) in m_nc.faces]
    @test all(>(0.0), areas_nc)
    @test sum(areas_nc) ≈ 131.0 * sc^2

    # Validation errors: zero index, out-of-bounds positive/negative, malformed f/v, bad numbers, empty file
    for (fname, content) in (
        ("bad_zero.obj",  "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 0 1 2\n"),
        ("bad_oob.obj",   "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 4\n"),
        ("bad_neg.obj",   "v 0 0 0\nv 1 0 0\nv 0 1 0\nf -4 -2 -1\n"),
        ("bad_f2.obj",    "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2\n"),
        ("bad_v2.obj",    "v 0 0\n"),
        ("bad_numv.obj",  "v oops 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n"),
        ("bad_numf.obj",  "v 0 0 0\nv 1 0 0\nv 0 1 0\nf nope 2 3\n"),
        ("bad_empty.obj", "# comment only\nv 0 0 0\n"),
    )
        p_bad = joinpath(temp, fname)
        write(p_bad, content)
        @test_throws ArgumentError import_obj(p_bad)
    end
end
