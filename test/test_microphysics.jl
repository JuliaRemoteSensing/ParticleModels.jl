@testset "hydrometeor microphysical relations" begin
    # Raindrop axis ratios monotonically decrease with diameter for D >= 1 mm
    for m in (:brandes2002, :thurai2007, :pruppacher_beard1970)
        ar1 = raindrop_axis_ratio(1.0e-3; model=m)
        ar3 = raindrop_axis_ratio(3.0e-3; model=m)
        ar5 = raindrop_axis_ratio(5.0e-3; model=m)
        @test 0.9 < ar1 <= 1.0
        @test ar1 > ar3 > ar5 > 0.5
    end
    @test 0.5 < raindrop_axis_ratio(9.0 * 1e-3; model=:brandes2002) < 0.6 # exact 9 mm boundary without ULP fail
    @test_throws ArgumentError raindrop_axis_ratio(10.0e-3)
    @test_throws ArgumentError raindrop_axis_ratio(2.0e-3; model=:unknown)
    @test_throws ArgumentError MassDiameterRelation(Inf, 1.9)

    # raindrop_particle preserves equivolumetric diameter
    rp_bc = raindrop_particle(3.0e-3; shape_model=:beard_chuang)
    @test rp_bc.shape isa BeardChuangRaindrop
    rp_sph = raindrop_particle(3.0e-3; shape_model=:spheroid)
    @test rp_sph.shape isa Spheroid
    @test isapprox(equivalent_radius(rp_sph.shape), 1.5e-3; rtol=1e-12)

    # Mass-diameter relations & effective snow density
    bf = brown_francis_1995()
    hg = hogan_2012()
    hf = heymsfield_2010(:composite)
    @test particle_mass(bf, 2.0e-3) > particle_mass(hg, 2.0e-3) > 0.0
    @test effective_snow_density(bf, 5.0e-5) ≈ 917.0 # small crystal (< 97 μm) capped at solid ice density
    @test 20.0 < effective_snow_density(bf, 3.0e-3) < 300.0
    @test effective_snow_density(hf, 3.0e-3) < 917.0
    for reg in (:cold, :warm, :convective)
        @test heymsfield_2010(reg).b == 2.1
    end
    @test_throws ArgumentError heymsfield_2010(:bogus)

    sp = snow_particle(3.0e-3; mass_relation=bf, liquid_water_fraction=0.03)
    @test sp.shape isa Spheroid
    eps_s = epsilon_at(sp.medium, 0.0, 0.0, 0.0, 10e9, 272.15)
    @test real(eps_s) > 1.0 && imag(eps_s) > 0.0
    # Wet/melting snow works above 273.15 K (ice inclusions stay at 0 °C)
    eps_melt = epsilon_at(sp.medium, 0.0, 0.0, 0.0, 10e9, 275.15)
    @test real(eps_melt) > 1.0 && imag(eps_melt) > 0.0
end
