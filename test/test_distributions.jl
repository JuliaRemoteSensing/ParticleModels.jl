@testset "particle size distributions" begin
    mp = marshall_palmer_psd(10.0)
    @test total_number(mp) ≈ mp.N0 / mp.Lambda
    @test mean_diameter(mp) ≈ 1.0 / mp.Lambda
    @test effective_radius(mp) ≈ 1.5 / mp.Lambda
    @test cdf(mp, 0.0) == 0.0 && 0.0 < cdf(mp, 1.0 / mp.Lambda) < 1.0
    Ds, ws = size_quadrature(mp, 400; D_min=0.0, D_max=10.0 / mp.Lambda)
    @test isapprox(sum(ws), total_number(mp); rtol=1e-3)
    @test isapprox(sum(ws .* Ds), moment(mp, 1); rtol=1e-3)

    gm = GammaPSD(1e5, 2.0, 2000.0)
    @test total_number(gm) ≈ 1e5 * 2.0 / 2000.0^3
    @test mean_diameter(gm) ≈ 3.0 / 2000.0
    @test effective_radius(gm) ≈ 0.5 * 5.0 / 2000.0
    @test isapprox(cdf(gm, 3.0 / 2000.0), 0.5768099; atol=1e-4)
    @test cdf(gm, Inf) == 1.0
    @test isfinite(moment(GammaPSD(1.0, 1000.0, 1000.0), 0.0))
    @test isinf(pdf(GammaPSD(1.0, -0.5, 10.0), 0.0))

    ln = LogNormalPSD(1000.0, 0.2e-6, 1.6)
    @test total_number(ln) ≈ 1000.0
    @test cdf(ln, 0.2e-6) ≈ 0.5 atol=1e-6 # median diameter
    @test effective_radius(ln) ≈ 0.5 * 0.2e-6 * exp(2.5 * log(1.6)^2)
    Ds_ln, ws_ln = size_quadrature(ln, 500; D_min=1e-8, D_max=2.0e-6)
    @test isapprox(sum(ws_ln), 1000.0; rtol=2e-3)

    @test_throws ArgumentError GammaPSD(1.0, -1.0, 1.0)
    @test_throws ArgumentError LogNormalPSD(1.0, 1.0, 1.0)
    @test_throws ArgumentError moment(ln, Inf)
end
