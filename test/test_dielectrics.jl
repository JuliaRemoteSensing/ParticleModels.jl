@testset "dielectrics" begin
    model = ConstantPermittivity(3.2 - 0.1im)
    @test epsilon(model, 10e9, 273.15) == 3.2 - 0.1im
    @test epsilon(model; frequency=10e9, temperature=273.15) == 3.2 - 0.1im

    m = 1.5 + 0.02im
    eps = refractive_index_to_epsilon(m)
    @test epsilon_to_refractive_index(eps) ≈ m
    @test loss_tangent(3.0 - 0.3im) ≈ 0.1
    @test complex_permittivity(3.0, -0.1) == 3.0 - 0.1im

    # Air permittivity
    @test epsilon(air_permittivity(), 10e9, 273.15) == 1.0006 + 0im
    @test epsilon(AirPermittivity(1.0005), 10e9, 273.15) == 1.0005 + 0im

    # Single & Double Debye models + time-harmonic sign conventions
    sd_plus = SingleDebyeModel(80.0, 4.9, 17e9)
    sd_minus = SingleDebyeModel(80.0, 4.9, 17e9; convention=:exp_minus_iwt)
    @test epsilon(sd_plus, 0.0, 293.15) ≈ 80.0 + 0im
    @test epsilon(sd_plus, 17e9, 293.15) ≈ ComplexF64(0.5 * (80.0 + 4.9), -0.5 * (80.0 - 4.9))
    @test epsilon(sd_minus, 17e9, 293.15) ≈ conj(epsilon(sd_plus, 17e9, 293.15))

    dd = DoubleDebyeModel(80.0, 5.4, 3.52, 17e9, 680e9)
    @test epsilon(dd, 0.0, 293.15) ≈ 80.0 + 0im
    @test real(epsilon(dd, 1e13, 293.15)) ≈ 3.52 atol=0.1

    # Liebe, Hufford & Manabe (1991) / ITU-R P.840 liquid water permittivity
    water = water_permittivity()
    eps_w_dc = epsilon(water, 0.0, 273.15)
    @test isapprox(real(eps_w_dc), 87.81; atol=0.2)
    @test imag(eps_w_dc) == 0.0
    eps_w_10_0c = epsilon(water, 10e9, 273.15)
    @test 35.0 < real(eps_w_10_0c) < 46.0
    @test -45.0 < imag(eps_w_10_0c) < -30.0
    eps_w_10_20c = epsilon(water, 10e9, 293.15)
    @test real(eps_w_10_20c) > real(eps_w_10_0c) # higher relaxation frequency at 20 °C
    eps_w_minus = epsilon(water_permittivity(; convention=:exp_minus_iwt), 10e9, 273.15)
    @test eps_w_minus ≈ conj(eps_w_10_0c)

    # Mätzler (2006) / ITU-R P.527 pure microwave ice permittivity
    ice = ice_permittivity()
    eps_i_10 = epsilon(ice, 10e9, 263.15)
    @test isapprox(real(eps_i_10), 3.179; atol=0.01)
    @test -5e-3 < imag(eps_i_10) < -1e-4
    eps_i_89 = epsilon(ice, 89e9, 263.15)
    @test real(eps_i_89) ≈ real(eps_i_10)
    @test abs(imag(eps_i_89)) > abs(imag(eps_i_10)) # lattice-tail absorption grows with f
    @test epsilon(ice_permittivity(; convention=:exp_minus_iwt), 10e9, 263.15) ≈ conj(eps_i_10)

    # Dry and wet snow effective permittivity
    dry_snow = SnowPermittivity(300.0)
    wet_snow = SnowPermittivity(300.0; liquid_water_fraction=0.05)
    eps_dry = epsilon(dry_snow, 10e9, 268.15)
    eps_wet = epsilon(wet_snow, 10e9, 268.15)
    eps_ice = epsilon(ice, 10e9, 268.15)
    @test 1.0006 < real(eps_dry) < real(eps_ice)
    @test real(eps_wet) > real(eps_dry)
    @test abs(imag(eps_wet)) > abs(imag(eps_dry))
    @test epsilon(SnowPermittivity(917.0), 10e9, 268.15) ≈ eps_ice

    # Validation errors
    @test_throws ArgumentError SingleDebyeModel(-1.0, 2.0, 1e9)
    @test_throws ArgumentError SingleDebyeModel(10.0, 2.0, 1e9; convention=:bogus)
    @test_throws ArgumentError epsilon(sd_plus, -1.0, 293.15)
    @test_throws ArgumentError epsilon(water, 2e12, 293.15)
    @test_throws ArgumentError epsilon(water, 10e9, 200.0)
    @test_throws ArgumentError epsilon(ice, 1e6, 260.0)
    @test_throws ArgumentError epsilon(ice, 10e9, 280.0)
    @test_throws ArgumentError SnowPermittivity(0.0)
    @test_throws ArgumentError SnowPermittivity(1000.0)
    @test_throws ArgumentError SnowPermittivity(300.0; liquid_water_fraction=1.0)

    # Cole-Cole & Havriliak-Negami reduce to SingleDebye at alpha=0, beta=1
    cc0 = ColeColeModel(80.0, 4.9, 17e9, 0.0)
    hn0 = HavriliakNegamiModel(80.0, 4.9, 17e9, 0.0, 1.0)
    @test epsilon(cc0, 10e9, 293.15) ≈ epsilon(sd_plus, 10e9, 293.15)
    @test epsilon(hn0, 10e9, 293.15) ≈ epsilon(sd_plus, 10e9, 293.15)
    cc_b = ColeColeModel(80.0, 4.9, 17e9, 0.25)
    @test abs(imag(epsilon(cc_b, 17e9, 293.15))) < abs(imag(epsilon(sd_plus, 17e9, 293.15))) # broadened peak
    @test epsilon(ColeColeModel(80.0, 4.9, 17e9, 0.25; convention=:exp_minus_iwt), 10e9, 293.15) ≈
          conj(epsilon(cc_b, 10e9, 293.15))

    # Drude, Lorentz & Drude-Lorentz dispersion
    dr = DrudeModel(1.0, 2.0e15, 1.0e13)
    eps_dr = epsilon(dr, 5.0e14, 293.15)
    @test real(eps_dr) < 0.0 && imag(eps_dr) < 0.0 # metallic below plasma frequency
    lor = LorentzModel(2.2, [(1.5, 3.0e13, 2.0e12)])
    eps_lor_res = epsilon(lor, 3.0e13, 293.15)
    @test real(eps_lor_res) ≈ 2.2
    @test imag(eps_lor_res) < 0.0
    dl = DrudeLorentzModel(1.0, 2.0e15, 1.0e13, [(1.5, 3.0e13, 2.0e12)])
    @test epsilon(dl, 5.0e14, 293.15) ≈
          epsilon(dr, 5.0e14, 293.15) + epsilon(lor, 5.0e14, 293.15) - 2.2

    # TabulatedPermittivity (frequency and wavelength tables, linear & log-freq)
    tab_f = TabulatedPermittivity([1e9, 10e9, 100e9], [80.0 - 5.0im, 40.0 - 35.0im, 6.0 - 10.0im])
    @test epsilon(tab_f, 5.5e9, 293.15) ≈ 60.0 - 20.0im
    @test_throws ArgumentError epsilon(tab_f, 0.5e9, 293.15)
    tab_w = TabulatedPermittivity([1.0e-6, 0.5e-6], [1.33 + 0.01im, 1.34 + 0.02im];
        is_wavelength=true, from_refractive_index=true, log_frequency=true, clamp_bounds=true)
    @test epsilon(tab_w, 299792458.0 / 0.5e-6, 293.15) ≈ (1.34 + 0.02im)^2
    @test epsilon(tab_w, 1e16, 293.15) ≈ (1.34 + 0.02im)^2 # clamped

    # Meissner & Wentz (2004/2012) pure water & 35 PSU seawater vs Liebe (1991) & TKC (2016)
    mw_pure = MeissnerWentzWaterPermittivity(; salinity=0.0)
    mw_sea = MeissnerWentzWaterPermittivity(; salinity=35.0)
    tkc = TurnerKneifelCadedduWaterPermittivity()
    eps_mw_10 = epsilon(mw_pure, 10e9, 293.15)
    eps_tkc_10 = epsilon(tkc, 10e9, 293.15)
    eps_lhm_10 = epsilon(water, 10e9, 293.15)
    @test isapprox(real(eps_mw_10), real(eps_lhm_10); rtol=0.03)
    @test isapprox(real(eps_tkc_10), real(eps_lhm_10); rtol=0.03)
    @test isapprox(imag(eps_tkc_10), imag(eps_lhm_10); rtol=0.05)
    # Supercooled cloud water at -25 °C (248.15 K)
    eps_tkc_sc = epsilon(tkc, 89e9, 248.15)
    @test real(eps_tkc_sc) > 3.0 && imag(eps_tkc_sc) < 0.0
    # Seawater at L-band (1.4 GHz, 20 °C): ionic conductivity creates large negative Im(ε)
    eps_sea_l = epsilon(mw_sea, 1.4e9, 293.15)
    @test 68.0 < real(eps_sea_l) < 76.0
    @test imag(eps_sea_l) < -50.0 # ionic conductivity dominates at L-band

    # Hufford (1991) ice vs Mätzler (2006) ice agreement at 10 GHz & 200 GHz
    huff = HuffordIcePermittivity()
    eps_h_10 = epsilon(huff, 10e9, 263.15)
    @test isapprox(real(eps_h_10), real(eps_i_10); rtol=1e-3)
    @test isapprox(imag(eps_h_10), imag(eps_i_10); rtol=0.2)
    @test imag(epsilon(huff, 500e9, 263.15)) < 0.0 # extends to 1 THz

    # Dobson (1985) / Peplinski (1995) moist soil (L-band 1.2 GHz & C-band 5 GHz)
    soil_dry = DobsonSoilPermittivity(0.0; sand_fraction=0.5, clay_fraction=0.2)
    soil_wet = DobsonSoilPermittivity(0.3; sand_fraction=0.5, clay_fraction=0.2)
    @test 2.5 < real(epsilon(soil_dry, 5e9, 293.15)) < 3.5
    @test imag(epsilon(soil_dry, 5e9, 293.15)) == 0.0
    eps_sw_5 = epsilon(soil_wet, 5e9, 293.15)
    eps_sw_12 = epsilon(soil_wet, 1.2e9, 293.15)
    @test 12.0 < real(eps_sw_5) < 25.0 && imag(eps_sw_5) < 0.0
    @test 12.0 < real(eps_sw_12) < 25.0 && imag(eps_sw_12) < 0.0

    # Ulaby & El-Rayes (1987) vegetation dual-dispersion model
    veg_dry = UlabyElRayesVegetationPermittivity(0.1)
    veg_moist = UlabyElRayesVegetationPermittivity(0.6)
    eps_vd = epsilon(veg_dry, 5e9, 293.15)
    eps_vm = epsilon(veg_moist, 5e9, 293.15)
    @test real(eps_vm) > real(eps_vd) > 1.5
    @test abs(imag(eps_vm)) > abs(imag(eps_vd)) > 0.0

    # Extra validation errors
    @test_throws ArgumentError ColeColeModel(10.0, 2.0, 1e9, 1.0)
    @test_throws ArgumentError HavriliakNegamiModel(10.0, 2.0, 1e9, 0.2, 0.0)
    @test_throws ArgumentError epsilon(dr, 0.0, 293.15)
    @test_throws ArgumentError MeissnerWentzWaterPermittivity(; salinity=45.0)
    @test_throws ArgumentError epsilon(mw_sea, 0.0, 293.15)
    @test_throws ArgumentError DobsonSoilPermittivity(0.2; sand_fraction=0.7, clay_fraction=0.5)
    @test_throws ArgumentError UlabyElRayesVegetationPermittivity(0.9)
end
