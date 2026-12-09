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
end
