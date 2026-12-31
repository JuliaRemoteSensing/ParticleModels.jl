@testset "Basilisk CFD shape and output parsing" begin
    r = 2.0e-3
    sphere = CFDRaindrop(fill(r, 181))
    @test_throws ArgumentError CFDRaindrop([r, r])
    @test_throws ArgumentError CFDRaindrop([r, NaN, r])
    @test volume(sphere) ≈ (4π / 3) * r^3
    @test surface_area(sphere) ≈ 4π * r^2
    @test radius_at(CFDRaindrop([r, 2r, 3r]), π / 4) ≈ 1.5r
    @test contains(sphere, 0, 0, 0)
    @test !contains(sphere, r, r, 0)
    @test bounding_box(sphere) == ((-r, -r, -r), (r, r, r))
    mesh = to_mesh(sphere; resolution=(16, 32))
    edge_counts = Dict{Tuple{Int,Int},Int}()
    for (a, b, c) in mesh.faces, edge in (minmax(a, b), minmax(b, c), minmax(c, a))
        edge_counts[edge] = get(edge_counts, edge, 0) + 1
    end
    @test all(==(2), values(edge_counts))
    @test length(unique(mesh.vertices)) == length(mesh.vertices)
    signed_volume = sum(mesh.faces) do (i, j, k)
        a, b, c = mesh.vertices[i], mesh.vertices[j], mesh.vertices[k]
        sum(a[q] * (b[mod1(q + 1, 3)] * c[mod1(q + 2, 3)] -
            b[mod1(q + 2, 3)] * c[mod1(q + 1, 3)]) for q in 1:3) / 6
    end
    @test signed_volume ≈ volume(sphere) rtol=0.02
    @test_throws ArgumentError simulate_raindrop(0.0)
    @test_throws ArgumentError simulate_raindrop(4e-3; maxlevel=6)
    @test_throws ArgumentError simulate_raindrop(4e-3; domain_diameters=1e5)
    @test_throws ArgumentError simulate_raindrop(4e-3; backend=:unknown)

    mktempdir() do dir
        history = joinpath(dir, "history.csv")
        profile = joinpath(dir, "profile.csv")
        v = volume(sphere)
        write(history, "time_s,volume_m3,center_z_m,velocity_z_m_s\n0,$v,0,0\n0.01,$v,-0.0005,-0.1\n")
        write(joinpath(dir, "interface_facets.dat"), "0 0.5\n0.1 0.49\n")
        write_profile(x) = open(profile, "w") do io
            println(io, "theta_rad,radius_m")
            for j in 0:8
                println(io, π * j / 8, ',', x)
            end
        end
        write_profile(r)
        parse_result() = ParticleModels._read_basilisk_result(dir, :native, 0.01, 9)
        result = parse_result()
        @test result.shape isa CFDRaindrop
        @test result.profile_volume_error < 1e-6
        p = raindrop_snapshot(result)
        @test p.metadata[:cfd_center_z_m] == -0.0005
        @test to_transition_matrices(p; frequency=10e9).shape.model == :basilisk_raindrop
        dda = to_dda_dipoles(p; dx=2e-4, frequency=10e9)
        fdtd = to_fdtd_grid(p; dx=2e-4, frequency=10e9)
        @test length(dda.indices) == count(fdtd.mask) > 0
        @test length(dda.refractive_indices) == length(fdtd.materials) == 1
        write_profile(NaN)
        @test parse_result().shape === nothing
        @test_throws ArgumentError raindrop_snapshot(parse_result())
        write_profile(2r)
        @test parse_result().shape === nothing
        @test parse_result().profile_volume_error > 0.05
        write(profile, "radius,theta\n")
        @test_throws ErrorException parse_result()
    end
end
