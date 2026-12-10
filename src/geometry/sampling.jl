function _resolution_counts(resolution)
    if resolution === :low
        return 16, 32
    elseif resolution === :medium
        return 32, 64
    elseif resolution === :high
        return 64, 128
    elseif resolution isa Tuple && length(resolution) == 2
        ntheta = Int(resolution[1])
        nphi = Int(resolution[2])
        ntheta >= 3 && nphi >= 6 || throw(ArgumentError("mesh resolution is too small"))
        return ntheta, nphi
    else
        throw(ArgumentError("resolution must be :low, :medium, :high, or (ntheta, nphi)"))
    end
end

function _ellipsoid_surface_points(a, b, c; ntheta=32, nphi=64)
    points = Point3[]
    sizehint!(points, (ntheta + 1) * nphi)
    for itheta in 0:ntheta
        theta = pi * itheta / ntheta
        st = sin(theta)
        ct = cos(theta)
        for iphi in 0:(nphi - 1)
            phi = 2pi * iphi / nphi
            push!(points, (a * st * cos(phi), b * st * sin(phi), c * ct))
        end
    end
    return points
end

function _latlon_faces(ntheta, nphi)
    faces = NTuple{3,Int}[]
    sizehint!(faces, 2 * ntheta * nphi)
    idx(i, j) = i * nphi + mod(j, nphi) + 1
    for i in 0:(ntheta - 1), j in 0:(nphi - 1)
        a = idx(i, j)
        b = idx(i + 1, j)
        c = idx(i + 1, j + 1)
        d = idx(i, j + 1)
        push!(faces, (a, b, c))
        push!(faces, (a, c, d))
    end
    return faces
end

_mesh_from_latlon(a, b, c; resolution=:medium) = begin
    ntheta, nphi = _resolution_counts(resolution)
    SurfaceMesh(_ellipsoid_surface_points(a, b, c; ntheta=ntheta, nphi=nphi),
        _latlon_faces(ntheta, nphi))
end

function _star_shaped_mesh(rfn, ntheta::Int, nphi::Int)
    points = Point3[]
    sizehint!(points, (ntheta + 1) * nphi)
    for itheta in 0:ntheta
        theta = π * itheta / ntheta
        st, ct = sin(theta), cos(theta)
        for iphi in 0:(nphi - 1)
            phi = 2π * iphi / nphi
            r = Float64(rfn(theta, phi))
            push!(points, (r * st * cos(phi), r * st * sin(phi), r * ct))
        end
    end
    return SurfaceMesh(points, _latlon_faces(ntheta, nphi))
end

function _radial_normals(points)
    return [_normalize3(p) for p in points]
end

function _ellipsoid_normals(points, a, b, c)
    return [_normalize3((p[1] / a^2, p[2] / b^2, p[3] / c^2)) for p in points]
end
