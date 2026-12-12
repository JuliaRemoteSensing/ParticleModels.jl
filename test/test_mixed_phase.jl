@testset "Resolved mixed-phase precipitation" begin
    @testset "Imported lattice" begin
        lattice = read_lattice_shape(IOBuffer("# indices\n-1 0 0\n0 0 0 # ice\n-1 0 0\n");
            dx=0.2)
        @test volume(lattice) ≈ 2 * 0.2^3
        @test surface_area(lattice) ≈ 10 * 0.2^2
        @test bounding_box(lattice)[1][1] ≈ -0.3
        @test contains(lattice, (-0.2, 0, 0))
        @test contains(lattice, (0, 0, 0))
        @test !contains(lattice, (0.1, 0, 0))
        @test !contains(lattice, (NaN, 0, 0))
        @test length(to_mesh(lattice).faces) == 20
        mesh = to_igom_mesh(Particle(lattice, HomogeneousMedium(3.2)))
        @test mesh.volume ≈ volume(lattice)
        @test mesh.surface_area ≈ surface_area(lattice)
        for (y, z) in ((0.0, 0.0), (0.05, -0.05))
            @test contains(lattice, (-0.1, y, z))
        end
        grid = voxelize(lattice; dx=0.2, padding=0.2)
        @test size(grid.mask) == (4, 3, 3)
        @test count(grid.mask) == 2
        @test grid.x[2:3] ≈ [-0.2, 0.0]
        @test count(voxelize(lattice; dx=0.1).mask) == 16
        @test_throws ArgumentError read_lattice_shape(IOBuffer("1 2 3.4"); dx=1)
        @test_throws ArgumentError read_lattice_shape(IOBuffer("1 2 3 4"); dx=1)
        @test_throws ArgumentError read_lattice_shape(IOBuffer("# empty\n"); dx=1)
        @test_throws ArgumentError LatticeShape([(0, 0, 0)]; dx=Inf)
    end

    @testset "Snow melting and solver inputs" begin
        shape = LatticeShape(Iterators.product(-1:1, -1:1, -1:1); dx=0.2)
        melt(f, seed=7) = lattice_melt_particle(shape; dx=0.2, melt_fraction=f,
            seed, ice=3.2, water=80 + 5im)
        dry, first_cell, later, liquid = melt(0), melt(1 / 27), melt(0.35), melt(1)
        first_grid = voxelize(first_cell; dx=0.2)
        later_grid = voxelize(later; dx=0.2)
        @test first_grid.epsilon[2, 2, 2] ≈ 3.2
        @test count(==(80 + 5im), first_grid.epsilon) == 1
        @test count(==(80 + 5im), later_grid.epsilon) == 9
        @test all(later_grid.epsilon[first_grid.epsilon .== 80 + 5im] .== 80 + 5im)
        @test later_grid.epsilon == voxelize(melt(0.35); dx=0.2).epsilon
        @test all(==(3.2), voxelize(dry; dx=0.2).epsilon)
        @test all(==(80 + 5im), voxelize(liquid; dx=0.2).epsilon)
        @test volume(later.shape) == volume(shape)
        @test epsilon_at(later.medium, (1, 2, 3)) == 1
        @test to_transition_matrices(later).shape.kind === :lattice
        fdtd = to_fdtd_grid(later; dx=0.2, frequency=10e9)
        @test fdtd.eps_real == real.(later_grid.epsilon)
        @test fdtd.eps_imag == imag.(later_grid.epsilon)
        @test count(>(0), fdtd.sigma) == 9
        mktempdir() do dir
            path = joinpath(dir, "snow.geom")
            dda = export_adda(path, later; dx=0.2, frequency=10e9)
            @test length(dda.indices) == count(fdtd.mask)
            for ((i, j, k), mid) in zip(dda.indices, dda.material_ids)
                @test dda.refractive_indices[mid]^2 ≈
                    fdtd.materials[fdtd.material_ids[i+1, j+1, k+1]]
            end
            @test isfile(path)
        end
        @test_throws ArgumentError melt(-0.1)
        @test_throws ArgumentError melt(NaN)
    end

    @testset "Directional rime" begin
        shape = LatticeShape([(0, 0, 0), (0, 1, 0)]; dx=0.25)
        run(n; side=:positive) = rimed_snow_particle(shape; dx=0.25,
            rime_voxels=n, axis=:x, side, seed=3, ice=3.2)
        rimed = run(5)
        @test rimed.shape.cells == run(5).shape.cells
        @test issubset(shape.cells, rimed.shape.cells)
        @test volume(rimed.shape) ≈ 7 * 0.25^3
        @test surface_area(rimed.shape) > surface_area(shape)
        @test rimed.metadata[:rime_fraction] ≈ 5 / 7
        @test any(c -> c[1] > 0, rimed.shape.cells)
        @test all(c -> c[1] <= 0, run(5; side=:negative).shape.cells)
        @test run(0).shape.cells == shape.cells
        @test_throws ArgumentError run(-1)
    end

    @testset "Mass-conserving hail" begin
        r0 = 3e-3
        for f in (0, 0.01, 0.25, 0.75, 1)
            p = melting_hail_particle(r0; melt_fraction=f, ice=3.2, water=80 + 5im)
            rc = p.metadata[:ice_core_radius]
            vi = 4pi / 3 * rc^3
            vw = volume(p.shape) - vi
            @test 917vi + 1000vw ≈ 917 * 4pi / 3 * r0^3
            @test epsilon_at(p.medium, (0, 0, 0)) == (f == 1 ? 80 + 5im : 3.2)
            @test epsilon_at(p.medium, (p.shape.radius, 0, 0)) == (f == 0 ? 3.2 : 80 + 5im)
        end
        @test_throws ArgumentError melting_hail_particle(r0; melt_fraction=2)
        @test_throws ArgumentError melting_hail_particle(r0; melt_fraction=0.5, rho_ice=Inf)
    end
end
