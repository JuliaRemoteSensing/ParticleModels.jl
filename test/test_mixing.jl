@testset "mixing models" begin
    materials = [1.0 + 0im, 4.0 + 0.1im]

    @test effective_permittivity(MaxwellGarnettMixing(; host=1), materials, [1.0, 0.0]) ≈
          1.0 + 0im
    @test real(effective_permittivity(MaxwellGarnettMixing(; host=1), materials, [0.7, 0.3])) > 1
    @test real(effective_permittivity(BruggemanMixing(), materials, [0.5, 0.5])) > 1
    @test effective_permittivity(LooyengaMixing(), materials, [1.0, 0.0]) ≈ 1.0 + 0im
    @test effective_permittivity(BMAMixing(; background=1), materials, [1.0, 0.0]) ≈ 1.0 + 0im
    @test real(effective_permittivity(EMAMixing(; method=:bruggeman), materials, [0.5, 0.5])) > 1

    bounds = wiener_bounds(materials, [0.5, 0.5])
    @test real(bounds.lower) <= real(bounds.upper)

    dielectric = EffectiveMedium(LooyengaMixing(), materials, [0.5, 0.5])
    @test epsilon(dielectric, 10e9, 263.15) ≈
          effective_permittivity(LooyengaMixing(), materials, [0.5, 0.5])

    pvs = effective_permittivity(PolderVanSantenMixing(), materials, [0.5, 0.5])
    bruggeman = effective_permittivity(BruggemanMixing(), materials, [0.5, 0.5])
    @test isapprox(pvs, bruggeman; rtol=1e-8, atol=1e-8)

    self_consistent = effective_permittivity(SelfConsistentMixing(), materials, [0.5, 0.5])
    @test isapprox(self_consistent, pvs; rtol=1e-10, atol=1e-10)

    @test effective_permittivity(SihvolaMixing(; host=1), materials, [1.0, 0.0]) ==
          1.0 + 0im
    @test real(effective_permittivity(HanaiMixing(; host=1), materials, [0.6, 0.4])) > 1
    @test effective_permittivity(RayleighMixing(; host=1), materials, [1.0, 0.0]) ==
          1.0 + 0im
end
