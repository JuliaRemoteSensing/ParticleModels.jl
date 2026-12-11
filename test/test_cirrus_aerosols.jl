@testset "cirrus and aerosol analytic shapes" begin
    ch = ChebyshevParticle(1.0, 0.1, 4)
    @test radius_at(ch, 0.0) ≈ 1.1
    @test contains(ch, 0.0, 0.0, 1.05) && !contains(ch, 0.0, 0.0, 1.2)
    @test volume(ch) > 0 && surface_area(ch) > 0
    @test !isempty(to_mesh(ch; resolution=:low).faces)

    ss_sph = SuperSpheroid(1.0, 1.0, 1.0) # n=1 reduces to unit sphere
    @test isapprox(volume(ss_sph), (4 / 3) * π; rtol=1e-12)
    ss_oct = SuperSpheroid(1.0, 1.0, 2.0) # n=2 reduces to regular octahedron (V = 4/3)
    @test isapprox(volume(ss_oct), 4 / 3; rtol=1e-12)
    @test isfinite(radius_at(SuperSpheroid(1.0, 1.0, 0.0005), π / 4, π / 4))
    @test contains(ss_oct, 0.3, 0.3, 0.3) && !contains(ss_oct, 0.5, 0.5, 0.5)
    @test !isempty(to_mesh(ss_oct; resolution=:low).faces)

    bul = HexagonalBullet(0.5, 1.0, 0.4)
    a_hex = 1.5 * sqrt(3.0) * 0.5^2
    @test volume(bul) ≈ a_hex * (1.0 + 0.4 / 3.0)
    @test contains(bul, 0.0, 0.0, 0.85) && !contains(bul, 0.0, 0.0, 0.95)
    @test !isempty(to_mesh(bul).faces)

    hol = HollowHexagonalColumn(0.5, 2.0; cavity_depth=0.5)
    @test volume(hol) ≈ a_hex * (2.0 - (2 / 3) * 0.5)
    @test contains(hol, 0.0, 0.0, 0.0)
    @test !contains(hol, 0.0, 0.0, 0.9)  # strictly inside top hollow cavity
    @test contains(hol, 0.4, 0.0, 0.9)   # on cavity wall boundary
    @test contains(hol, 0.5, 0.0, 1.0)   # on outer rim boundary
    @test contains(hol, 0.45, 0.0, 0.9)  # solid outer wall near rim
    @test !isempty(to_mesh(hol).faces)

    # HexagonalPrism.contains agrees with regular hexagon (vertices at phi = k*pi/3)
    hp = HexagonalPrism(1.0, 2.0)
    @test contains(hp, 0.5, 0.86, 0.0)
    @test !contains(hp, 0.0, 0.9, 0.0)
    @test !contains(hp, 0.95, 0.2, 0.0)

    @test_throws ArgumentError ChebyshevParticle(1.0, 1.0, 2)
    @test_throws ArgumentError HollowHexagonalColumn(0.5, 1.0; cavity_depth=0.6)

    # Helper: verify closed oriented 2-manifold, signed volume, and surface area of a SurfaceMesh
    function _check_closed_manifold(m::SurfaceMesh, vol_ref::Float64, area_ref::Float64)
        edges = Dict{Tuple{Int,Int}, Vector{Int}}()
        v6 = 0.0; area = 0.0
        for (i1, i2, i3) in m.faces
            for (a, b) in ((i1, i2), (i2, i3), (i3, i1))
                ek = a < b ? (a, b) : (b, a)
                push!(get!(edges, ek, Int[]), a < b ? 1 : -1)
            end
            p1, p2, p3 = m.vertices[i1], m.vertices[i2], m.vertices[i3]
            cx = (p2[2]-p1[2])*(p3[3]-p1[3]) - (p2[3]-p1[3])*(p3[2]-p1[2])
            cy = (p2[3]-p1[3])*(p3[1]-p1[1]) - (p2[1]-p1[1])*(p3[3]-p1[3])
            cz = (p2[1]-p1[1])*(p3[2]-p1[2]) - (p2[2]-p1[2])*(p3[1]-p1[1])
            da = 0.5 * hypot(cx, cy, cz)
            @test da > 0.0
            area += da
            v6 += p1[1]*(p2[2]*p3[3]-p2[3]*p3[2]) + p1[2]*(p2[3]*p3[1]-p2[1]*p3[3]) + p1[3]*(p2[1]*p3[2]-p2[2]*p3[1])
        end
        @test all(length(d) == 2 && sum(d) == 0 for d in values(edges))
        @test isapprox(v6 / 6.0, vol_ref; rtol=1e-12)
        @test isapprox(area, area_ref; rtol=1e-12)
    end

    # Regular N-gonal Bipyramid (N=3, 4, 6): closed manifold, exact mesh volume/area, tight bbox
    for (n, a, H) in ((3, 1.0, 0.9), (4, 1.0, 1.0 / sqrt(2.0)), (6, 0.8, 1.0))
        bp = Bipyramid(n, a, H)
        m = to_mesh(bp)
        @test length(m.faces) == 2 * n
        _check_closed_manifold(m, volume(bp), surface_area(bp))
        lo, hi = bounding_box(bp)
        @test lo[1] ≈ minimum(v[1] for v in m.vertices)
        @test hi[1] ≈ maximum(v[1] for v in m.vertices)
        @test lo[2] ≈ minimum(v[2] for v in m.vertices)
        @test hi[2] ≈ maximum(v[2] for v in m.vertices)
        @test lo[3] ≈ -H && hi[3] ≈ H
    end
    oct = Bipyramid(4, 1.0, 1.0 / sqrt(2.0))
    @test isapprox(volume(oct), sqrt(2.0) / 3.0; rtol=1e-12)
    @test isapprox(surface_area(oct), 2.0 * sqrt(3.0); rtol=1e-12)
    @test contains(oct, 0.0, 0.0, 0.5) && !contains(oct, 0.0, 0.0, 0.8)
    @test_throws ArgumentError Bipyramid(2, 1.0, 1.0)

    # Faceted Droxtal (N=3, 4, 6; BOTH hs > 0 AND hs == 0.0 closed 2-manifold!)
    for (n, a, ac, hs, ht) in (
        (3, 1.0, 0.5, 0.25, 0.8),
        (6, 0.8, 0.45, 0.35, 0.75),
        (6, 0.8, 0.45, 0.0,  0.75),
        (4, 0.9, 0.4,  0.0,  0.7),
    )
        dr = Droxtal(n, a, ac, hs, ht)
        m = to_mesh(dr)
        _check_closed_manifold(m, volume(dr), surface_area(dr))
        lo, hi = bounding_box(dr)
        @test lo[1] ≈ minimum(v[1] for v in m.vertices)
        @test hi[1] ≈ maximum(v[1] for v in m.vertices)
        @test lo[2] ≈ minimum(v[2] for v in m.vertices)
        @test hi[2] ≈ maximum(v[2] for v in m.vertices)
    end
    drx = Droxtal(6, 0.8, 0.45, 0.35, 0.75)
    @test contains(drx, 0.0, 0.0, 0.6) && !contains(drx, 0.0, 0.0, 0.8)
    @test_throws ArgumentError Droxtal(6, 0.8, 0.9, 0.35, 0.75)
    @test_throws ArgumentError Droxtal(6, 0.8, 0.45, 0.8, 0.75)
end
