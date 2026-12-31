"""
    CFDRaindrop(radii)

Axisymmetric, star-shaped drop with linearly interpolated radii (meters) on a
uniform polar-angle grid from `0` (`+z`) to `pi` (`-z`), endpoints included.
[`simulate_raindrop`](@ref) estimates this profile from a Basilisk CFD snapshot.
The particle coordinates are centered at the snapshot's liquid centroid.
"""
struct CFDRaindrop <: AbstractParticleShape
    radii::Vector{Float64}
    function CFDRaindrop(radii::AbstractVector{<:Real})
        length(radii) >= 3 || throw(ArgumentError("use at least three polar radii"))
        r = [_require_positive("polar radius", x) for x in radii]
        return new(r)
    end
end

function radius_at(s::CFDRaindrop, theta::Real, phi::Real=0)
    q = clamp(Float64(theta) / π, 0.0, 1.0) * (length(s.radii) - 1)
    i = min(floor(Int, q) + 1, length(s.radii) - 1)
    return s.radii[i] + (q - (i - 1)) * (s.radii[i + 1] - s.radii[i])
end

function contains(s::CFDRaindrop, x::Real, y::Real, z::Real)
    r = hypot(x, y, z)
    return iszero(r) || r <= radius_at(s, atan(hypot(x, y), z))
end

function _cfd_meridian_integral(s::CFDRaindrop, integrand)
    h = π / (length(s.radii) - 1)
    result = 0.0
    for i in 1:(length(s.radii) - 1)
        r1, r2 = s.radii[i], s.radii[i + 1]
        slope = (r2 - r1) / h
        # Three-point Gauss integration within each linear profile segment.
        for (x, w) in ((-sqrt(0.6), 5 / 9), (0.0, 8 / 9), (sqrt(0.6), 5 / 9))
            d = h * (1 + x) / 2
            result += w * sin((i - 1) * h + d) * integrand(r1 + slope * d, slope)
        end
    end
    return result * π * h
end

volume(s::CFDRaindrop) = _cfd_meridian_integral(s, (r, _) -> r^3 / 3)
surface_area(s::CFDRaindrop) = _cfd_meridian_integral(s, (r, dr) -> r * hypot(r, dr))

function bounding_box(s::CFDRaindrop)
    step = π / (length(s.radii) - 1)
    rxy, zlo, zhi = 0.0, 0.0, 0.0
    for i in 1:(length(s.radii) - 1)
        a, b = (i - 1) * step, i * step
        r = max(s.radii[i], s.radii[i + 1])
        rxy = max(rxy, r * (a <= π / 2 <= b ? 1.0 : max(sin(a), sin(b))))
        zlo, zhi = min(zlo, r * cos(b)), max(zhi, r * cos(a))
    end
    return ((-rxy, -rxy, zlo), (rxy, rxy, zhi))
end

function to_mesh(s::CFDRaindrop; resolution=:medium)
    ntheta, nphi = _resolution_counts(resolution)
    # One vertex at each pole keeps the mesh closed without zero-area faces.
    points = Point3[(0.0, 0.0, s.radii[1])]
    for i in 1:(ntheta - 1), j in 0:(nphi - 1)
        theta, phi = π * i / ntheta, 2π * j / nphi
        r = radius_at(s, theta)
        push!(points, (r * sin(theta) * cos(phi), r * sin(theta) * sin(phi), r * cos(theta)))
    end
    push!(points, (0.0, 0.0, -s.radii[end]))
    idx(i, j) = (i - 1) * nphi + mod(j, nphi) + 2
    faces = NTuple{3,Int}[]
    for j in 0:(nphi - 1)
        push!(faces, (1, idx(1, j), idx(1, j + 1)))
        for i in 1:(ntheta - 2)
            a, b, c, d = idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)
            push!(faces, (a, b, c), (a, c, d))
        end
        push!(faces, (idx(ntheta - 1, j), length(points), idx(ntheta - 1, j + 1)))
    end
    return SurfaceMesh(points, faces)
end
