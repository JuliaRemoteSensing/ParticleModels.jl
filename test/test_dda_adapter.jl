@testset "DDA adapters (ADDA & DDSCAT)" begin
    # Single-material sphere -> 3-column ADDA & DDSCAT shape.dat
    p_sph = Particle(Sphere(1.0), HomogeneousMedium(2.25 - 0.04im))
    d_sph = to_dda_dipoles(p_sph; dx=0.4)
    @test d_sph isa DDADipoleModel
    @test length(d_sph.indices) == length(d_sph.material_ids) > 10
    @test length(d_sph.refractive_indices) == 1
    @test imag(d_sph.refractive_indices[1]) > 0 # passive Im(m) >= 0

    # Multi-material core-shell sphere -> Nmat=2 ADDA & 2-domain DDSCAT
    p_cs = Particle(Sphere(1.0), CoreShellMedium(3.1 - 0.05im, 2.0 - 0.01im; core_radius=0.5))
    d_cs = to_dda_dipoles(p_cs; dx=0.35)
    @test length(d_cs.refractive_indices) == 2
    @test sort(unique(d_cs.material_ids)) == [1, 2]

    mktempdir() do dir
        adda1 = joinpath(dir, "sphere.adda")
        export_adda(adda1, d_sph)
        lines1 = readlines(adda1)
        @test length(lines1) == length(d_sph.indices)
        @test length(split(lines1[1])) == 3 # single-material 3-column ix iy iz

        adda2 = joinpath(dir, "coreshell.adda")
        export_adda(adda2, p_cs; dx=0.35)
        lines2 = readlines(adda2)
        @test lines2[1] == "Nmat=2"
        @test length(lines2) == length(d_cs.indices) + 1
        @test length(split(lines2[2])) == 4 # multi-material ix iy iz mat_id

        dd_path = joinpath(dir, "shape.dat")
        export_ddscat(dd_path, p_cs; dx=0.35)
        dd_lines = readlines(dd_path)
        @test length(dd_lines) == length(d_cs.indices) + 7
        @test occursin("= NAT", dd_lines[2])
        x0_vals = parse.(Float64, split(dd_lines[6])[1:3])
        @test all(x0_vals .<= 0.0) # DDSCAT X0 = -mean(indices) centers target at origin
        @test length(split(dd_lines[8])) == 7 # J IX IY IZ ICOMPX ICOMPY ICOMPZ
    end

    # Overflow-safe material deduplication on Drude metallic permittivity (|ε| ~ 1e12) & tiny tol
    p_gold = Particle(Sphere(1.0), HomogeneousMedium(DrudeModel(1.0, 2.18e15, 5.0e12)))
    d_gold = to_dda_dipoles(p_gold; dx=0.5, frequency=1.0e6, material_tol=1e-18)
    @test length(d_gold.refractive_indices) == 1
    @test_throws ArgumentError to_dda_dipoles(p_sph; dx=0.4, epsilon_medium=0.0)
end
