@testset "FDTD grid adapter" begin
    f = 10e9
    p_cs = Particle(Sphere(1.0e-3), CoreShellMedium(water_permittivity(), ice_permittivity(); core_radius=0.5e-3))
    fg = to_fdtd_grid(p_cs; dx=0.3e-3, frequency=f, temperature=272.15, padding=0.3e-3)
    @test fg isa FDTDGrid
    @test size(fg.eps_real) == size(fg.eps_imag) == size(fg.sigma) == size(fg.material_ids) == size(fg.mask)
    @test length(fg.materials) == 2
    @test all(fg.eps_imag .>= 0.0)
    @test all(fg.sigma .>= 0.0)
    # Verify exact SI conductivity relation σ = 2π f ε₀ ε''
    idx_occ = findfirst(fg.mask)
    @test fg.sigma[idx_occ] ≈ 2π * f * 8.854187817e-12 * fg.eps_imag[idx_occ]
    idx_bg = findfirst(.!fg.mask)
    @test fg.material_ids[idx_bg] == 0
    @test fg.eps_real[idx_bg] == 1.0
    @test_throws ArgumentError to_fdtd_grid(p_cs; dx=0.3e-3, frequency=-1.0)
end
