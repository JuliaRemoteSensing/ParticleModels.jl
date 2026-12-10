@testset "IGOM optical surface mesh adapter" begin
    p_hex = Particle(HexagonalPrism(0.6, 1.4), HomogeneousMedium(ice_permittivity()))
    om = to_igom_mesh(p_hex; frequency=10e9, temperature=263.15)
    @test om isa OpticalSurfaceMesh
    @test length(om.faces) == length(om.face_normals) == length(om.face_areas) == length(om.face_centroids)
    @test all(n -> isapprox(hypot(n...), 1.0; atol=1e-12), om.face_normals)
    @test imag(om.refractive_index) > 0.0 # passive Im(m) >= 0
    # Divergence-theorem volume matches analytic volume of HexagonalPrism
    @test isapprox(om.volume, volume(p_hex.shape); rtol=1e-10)
    @test isapprox(om.surface_area, surface_area(p_hex.shape); rtol=1e-10)
    # Verify outward normal alignment via (1/3) ∑ A_f (c_f · n_f) == V
    v_div = sum(om.face_areas[i] *
                (om.face_centroids[i][1] * om.face_normals[i][1] +
                 om.face_centroids[i][2] * om.face_normals[i][2] +
                 om.face_centroids[i][3] * om.face_normals[i][3])
                for i in eachindex(om.faces)) / 3.0
    @test isapprox(v_div, om.volume; rtol=1e-10)

    # Also test smooth sphere mesh convergence & zero degenerate pole faces
    p_sph = Particle(Sphere(1.0), HomogeneousMedium(2.25 + 0.02im))
    om_sph = to_igom_mesh(p_sph; resolution=:medium)
    @test isapprox(om_sph.volume, (4 / 3) * π; rtol=0.02)
    @test all(>(0.0), om_sph.face_areas)
    # Every sphere face normal points strictly outward (c_f · n_f > 0)
    @test all(i -> om_sph.face_centroids[i][1] * om_sph.face_normals[i][1] +
                   om_sph.face_centroids[i][2] * om_sph.face_normals[i][2] +
                   om_sph.face_centroids[i][3] * om_sph.face_normals[i][3] > 0.0,
              eachindex(om_sph.faces))

    # Shifted particle where origin (0,0,0) is outside still samples interior medium!
    p_shift = Particle(translate(Sphere(0.5), (5.0, 0.0, 0.0)), HomogeneousMedium(2.25 + 0.02im))
    om_shift = to_igom_mesh(p_shift; resolution=:low)
    @test isapprox(om_shift.refractive_index, epsilon_to_refractive_index(2.25 + 0.02im); rtol=1e-12)
end
