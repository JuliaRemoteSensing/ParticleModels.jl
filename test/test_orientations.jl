@testset "orientation distributions" begin
    # RandomOrientation normalizes to 1 over SO(3)
    ro = RandomOrientation()
    @test ro(0.3, 0.8, 1.2) ≈ 1 / (8π^2)
    @test orientation_pdf(ro, 0.0, π / 2, 0.0) ≈ 1 / (8π^2)
    ang_r, w_r = orientation_quadrature(ro, 20; n_alpha=4, n_gamma=2)
    @test length(ang_r) == 160 && sum(w_r) ≈ 1.0

    # FixedOrientation returns single angle with weight 1
    fo = FixedOrientation(0.2, 0.7, 1.1)
    ang_f, w_f = orientation_quadrature(fo)
    @test ang_f == [(0.2, 0.7, 1.1)] && w_f == [1.0]
    @test_throws ArgumentError orientation_pdf(fo, 0.2, 0.7, 1.1)
    @test_throws ArgumentError FixedOrientation(0.0, -0.1, 0.0)

    # GaussianCantingOrientation normalizes ∫_0^{2π} ∫_0^π ∫_0^{2π} p sin(β) dα dβ dγ == 1
    gc = GaussianCantingOrientation(0.0, deg2rad(12.0))
    n = 1000
    h = π / n
    integral = 4π^2 * sum(gc(0.0, (i - 0.5) * h, 0.0) * sin((i - 0.5) * h) * h for i in 1:n)
    @test isapprox(integral, 1.0; rtol=1e-4)
    @test gc(0.0, 0.0, 0.0) > gc(0.0, deg2rad(20.0), 0.0) > gc(0.0, π / 2, 0.0)
    ang_g, w_g = orientation_quadrature(gc, 32)
    @test length(ang_g) == 32 && sum(w_g) ≈ 1.0
    # Narrow sigma_beta (1e-4 rad) stays fast and never underflows quadrature weight
    gc_narrow = GaussianCantingOrientation(0.0, 1e-4)
    _, w_n = orientation_quadrature(gc_narrow, 32)
    @test sum(w_n) ≈ 1.0 && all(>=(0.0), w_n)
    @test_throws ArgumentError GaussianCantingOrientation(0.0, 0.0)
    @test_throws ArgumentError GaussianCantingOrientation(4.0, 0.2)
end
