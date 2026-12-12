const _PLOT_COLORS = [
    "#f8f9fa",
    "#2a9d8f",
    "#e9c46a",
    "#f4a261",
    "#457b9d",
    "#e76f51",
    "#8ab17d",
    "#b56576",
]

function _xml_escape(text)
    s = string(text)
    s = replace(s, "&" => "&amp;")
    s = replace(s, "<" => "&lt;")
    s = replace(s, ">" => "&gt;")
    s = replace(s, "\"" => "&quot;")
    return s
end

_label_color(label::Integer) = _PLOT_COLORS[mod(Int(label), length(_PLOT_COLORS)) + 1]

function _save_label_svg(path, labels::AbstractMatrix{<:Integer}; title="",
        legend=nothing, pixel_size=4)
    _ensure_parent(path)
    ny, nx = size(labels)
    items = isnothing(legend) ? Pair{Int,String}[] : collect(legend)
    title_height = isempty(string(title)) ? 0 : 24
    legend_height = isempty(items) ? 0 : 18 * length(items) + 8
    width = nx * pixel_size
    height = ny * pixel_size + title_height + legend_height
    y0 = title_height
    open(path, "w") do io
        println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
        println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\">")
        println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
        if title_height > 0
            println(io, "<text x=\"6\" y=\"17\" font-family=\"Arial, sans-serif\" font-size=\"14\" font-weight=\"bold\">$(_xml_escape(title))</text>")
        end
        @inbounds for iy in 1:ny, ix in 1:nx
            x = (ix - 1) * pixel_size
            y = y0 + (ny - iy) * pixel_size
            println(io, "<rect x=\"$x\" y=\"$y\" width=\"$pixel_size\" height=\"$pixel_size\" fill=\"$(_label_color(labels[iy, ix]))\"/>")
        end
        if !isempty(items)
            ly = y0 + ny * pixel_size + 12
            for (label, text) in items
                println(io, "<rect x=\"6\" y=\"$(ly - 9)\" width=\"10\" height=\"10\" fill=\"$(_label_color(label))\" stroke=\"#333\" stroke-width=\"0.5\"/>")
                println(io, "<text x=\"22\" y=\"$ly\" font-family=\"Arial, sans-serif\" font-size=\"11\">$(_xml_escape(text))</text>")
                ly += 18
            end
        end
        println(io, "</svg>")
    end
    return path
end

function _plane_point(u, v, w, plane)
    plane == :xy && return (u, v, w)
    plane == :xz && return (u, w, v)
    plane == :yz && return (w, u, v)
    throw(ArgumentError("plane must be :xy, :xz, or :yz"))
end

function _shape_extent(shape)
    lo, hi = bounding_box(shape)
    return maximum(abs, (lo[1], lo[2], lo[3], hi[1], hi[2], hi[3]))
end

function _coordinates(extent, n)
    n >= 2 || throw(ArgumentError("n must be at least 2"))
    step = 2extent / (n - 1)
    return [-extent + (i - 1) * step for i in 1:n]
end

"""
    slice_labels(shape; plane=:xy, n=160, extent=nothing, offset=0.0)

Return integer labels for a central slice through a shape.
"""
function slice_labels(shape::AbstractParticleShape; plane=:xy, n=160, extent=nothing,
        offset=0.0)
    extent_value = isnothing(extent) ? _shape_extent(shape) : Float64(extent)
    coords = _coordinates(extent_value, n)
    labels = zeros(Int, n, n)
    @inbounds for iy in 1:n, ix in 1:n
        p = _plane_point(coords[ix], coords[iy], Float64(offset), plane)
        labels[iy, ix] = contains(shape, p...) ? 1 : 0
    end
    return labels
end

function slice_labels(particle::Particle; plane=:xy, n=160, extent=nothing, offset=0.0)
    return slice_labels(particle.shape; plane=plane, n=n, extent=extent, offset=offset)
end

function slice_labels(grid::VoxelGrid; plane=:xy, index=nothing)
    if plane == :xy
        iz = isnothing(index) ? cld(length(grid.z), 2) : Int(index)
        return Int.(permutedims(grid.mask[:, :, iz], (2, 1)))
    elseif plane == :xz
        iy = isnothing(index) ? cld(length(grid.y), 2) : Int(index)
        return Int.(permutedims(grid.mask[:, iy, :], (2, 1)))
    elseif plane == :yz
        ix = isnothing(index) ? cld(length(grid.x), 2) : Int(index)
        return Int.(permutedims(grid.mask[ix, :, :], (2, 1)))
    end
    throw(ArgumentError("plane must be :xy, :xz, or :yz"))
end

"""
    plot_particle(path, shape_or_particle; kwargs...)

Write an SVG central-slice plot for a shape or particle.
"""
function plot_particle(path::AbstractString, shape::AbstractParticleShape; plane=:xy,
        n=160, extent=nothing, offset=0.0, pixel_size=4, title=string(nameof(typeof(shape))))
    labels = slice_labels(shape; plane=plane, n=n, extent=extent, offset=offset)
    return _save_label_svg(path, labels; title=title,
        legend=[0 => "outside", 1 => "inside"], pixel_size=pixel_size)
end

function plot_particle(path::AbstractString, particle::Particle; plane=:xy, n=160,
        extent=nothing, offset=0.0, pixel_size=4, title=string(nameof(typeof(particle.shape))))
    labels = slice_labels(particle; plane=plane, n=n, extent=extent, offset=offset)
    eps = epsilon_at(particle.medium, 0.0, 0.0, 0.0, 0.0, 293.15)
    return _save_label_svg(path, labels; title=title,
        legend=[0 => "background", 1 => "medium eps=$(round(eps; digits=4))"],
        pixel_size=pixel_size)
end

"""
    plot_voxels(path, grid; plane=:xy, index=nothing)

Write an SVG occupancy slice of a `VoxelGrid`.
"""
function plot_voxels(path::AbstractString, grid::VoxelGrid; plane=:xy, index=nothing,
        pixel_size=5, title="VoxelGrid")
    labels = slice_labels(grid; plane=plane, index=index)
    return _save_label_svg(path, labels; title=title,
        legend=[0 => "empty", 1 => "occupied"], pixel_size=pixel_size)
end

function _project_point(p, plane)
    plane == :xy && return (p[1], p[2])
    plane == :xz && return (p[1], p[3])
    plane == :yz && return (p[2], p[3])
    throw(ArgumentError("plane must be :xy, :xz, or :yz"))
end

"""
    plot_surface_mesh(path, shape_or_mesh; plane=:xy, resolution=:medium)

Write an SVG orthographic projection of mesh triangle edges.
"""
function plot_surface_mesh(path::AbstractString, mesh::SurfaceMesh; plane=:xy,
        width=520, height=520, title="Surface mesh")
    _ensure_parent(path)
    projected = [_project_point(v, plane) for v in mesh.vertices]
    xs = [p[1] for p in projected]
    ys = [p[2] for p in projected]
    xmin, xmax = minimum(xs), maximum(xs)
    ymin, ymax = minimum(ys), maximum(ys)
    span = max(xmax - xmin, ymax - ymin, eps(Float64))
    margin = 28.0
    scale = min(width - 2margin, height - 2margin) / span
    mapxy(p) = (margin + (p[1] - xmin) * scale,
        height - margin - (p[2] - ymin) * scale)
    open(path, "w") do io
        println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
        println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\">")
        println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
        println(io, "<text x=\"12\" y=\"20\" font-family=\"Arial, sans-serif\" font-size=\"14\" font-weight=\"bold\">$(_xml_escape(title))</text>")
        for face in mesh.faces
            pts = [mapxy(projected[i]) for i in face]
            path_data = "M $(pts[1][1]) $(pts[1][2]) L $(pts[2][1]) $(pts[2][2]) L $(pts[3][1]) $(pts[3][2]) Z"
            println(io, "<path d=\"$path_data\" fill=\"none\" stroke=\"#264653\" stroke-width=\"0.7\" opacity=\"0.55\"/>")
        end
        println(io, "</svg>")
    end
    return path
end

plot_surface_mesh(path::AbstractString, shape::AbstractParticleShape; resolution=:medium,
    kwargs...) = plot_surface_mesh(path, to_mesh(shape; resolution=resolution); kwargs...)

function _hex_byte(x)
    n = clamp(round(Int, x), 0, 255)
    digits = "0123456789ABCDEF"
    return string(digits[div(n, 16) + 1], digits[mod(n, 16) + 1])
end

function _shade_color(base_color, shade)
    r, g, b = base_color
    return "#" * _hex_byte(r * shade) * _hex_byte(g * shade) * _hex_byte(b * shade)
end

function _camera_basis(camera)
    view = _normalize3(camera)
    up0 = abs(_dot3(view, (0.0, 0.0, 1.0))) > 0.92 ? (0.0, 1.0, 0.0) : (0.0, 0.0, 1.0)
    right = _normalize3(_cross3(up0, view))
    up = _normalize3(_cross3(view, right))
    return view, right, up
end

function _project3d(p, right, up, view)
    return (_dot3(p, right), _dot3(p, up), _dot3(p, view))
end

function _render_mesh3d(path, mesh::SurfaceMesh; camera=(2.8, -3.4, 2.2),
        light=(1.5, -2.5, 3.0), width=720, height=560, title="3D mesh",
        base_color=(74, 144, 164), stroke_color="#173642", stroke_width=0.45)
    face_colors = fill(base_color, length(mesh.faces))
    return _render_colored_mesh3d(path, mesh, face_colors; camera=camera, light=light,
        width=width, height=height, title=title, stroke_color=stroke_color,
        stroke_width=stroke_width)
end

function _render_colored_mesh3d(path, mesh::SurfaceMesh, face_colors; camera=(2.8, -3.4, 2.2),
        light=(1.5, -2.5, 3.0), width=720, height=560, title="3D mesh",
        stroke_color="#173642", stroke_width=0.45)
    _ensure_parent(path)
    view, right, up = _camera_basis(camera)
    light_dir = _normalize3(light)
    projected = [_project3d(v, right, up, view) for v in mesh.vertices]
    xs = [p[1] for p in projected]
    ys = [p[2] for p in projected]
    xmin, xmax = minimum(xs), maximum(xs)
    ymin, ymax = minimum(ys), maximum(ys)
    span = max(xmax - xmin, ymax - ymin, eps(Float64))
    margin = 42.0
    scale = min(width - 2margin, height - 2margin) / span
    mapxy(p) = (margin + (p[1] - xmin) * scale,
        height - margin - (p[2] - ymin) * scale)

    faces = NamedTuple[]
    for (iface, face) in enumerate(mesh.faces)
        p1, p2, p3 = (mesh.vertices[i] for i in face)
        normal = _triangle_normal(p1, p2, p3)
        diffuse = max(0.0, _dot3(normal, light_dir))
        facing = _dot3(normal, view) >= 0 ? 1.0 : 0.58
        shade = facing * (0.34 + 0.66 * diffuse)
        pts = [mapxy(projected[i]) for i in face]
        depth = sum(projected[i][3] for i in face) / 3
        push!(faces, (depth=depth, shade=shade, pts=pts, color=face_colors[iface]))
    end
    sort!(faces, by=f -> f.depth)

    open(path, "w") do io
        println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
        println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\">")
        println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
        println(io, "<text x=\"16\" y=\"24\" font-family=\"Arial, sans-serif\" font-size=\"15\" font-weight=\"bold\">$(_xml_escape(title))</text>")
        for f in faces
            path_data = "M $(f.pts[1][1]) $(f.pts[1][2]) L $(f.pts[2][1]) $(f.pts[2][2]) L $(f.pts[3][1]) $(f.pts[3][2]) Z"
            println(io, "<path d=\"$path_data\" fill=\"$(_shade_color(f.color, f.shade))\" stroke=\"$stroke_color\" stroke-width=\"$stroke_width\" stroke-linejoin=\"round\"/>")
        end
        println(io, "</svg>")
    end
    return path
end

"""
    plot_surface_mesh3d(path, shape_or_mesh; resolution=:medium)

Write a shaded 3D SVG rendering of a surface mesh.
"""
plot_surface_mesh3d(path::AbstractString, mesh::SurfaceMesh; kwargs...) =
    _render_mesh3d(path, mesh; kwargs...)

plot_surface_mesh3d(path::AbstractString, shape::AbstractParticleShape; resolution=:medium,
    kwargs...) = plot_surface_mesh3d(path, to_mesh(shape; resolution=resolution); kwargs...)

"""
    plot_particle3d(path, shape_or_particle; resolution=:medium)

Write a shaded 3D SVG rendering of a particle shape.
"""
plot_particle3d(path::AbstractString, shape::AbstractParticleShape; kwargs...) =
    plot_surface_mesh3d(path, shape; kwargs...)

plot_particle3d(path::AbstractString, particle::Particle; kwargs...) =
    plot_surface_mesh3d(path, particle.shape; kwargs...)

function _add_quad_as_triangles!(vertices, faces, p1, p2, p3, p4)
    i = length(vertices) + 1
    push!(vertices, p1, p2, p3, p4)
    push!(faces, (i, i + 1, i + 2))
    push!(faces, (i, i + 2, i + 3))
    return nothing
end

function _add_quad_as_triangles!(vertices, faces, face_eps, eps_value, p1, p2, p3, p4)
    i = length(vertices) + 1
    push!(vertices, p1, p2, p3, p4)
    push!(faces, (i, i + 1, i + 2))
    push!(faces, (i, i + 2, i + 3))
    push!(face_eps, eps_value, eps_value)
    return nothing
end

function _voxel_boundary_mesh(grid::VoxelGrid)
    vertices = Point3[]
    faces = NTuple{3,Int}[]
    nx, ny, nz = size(grid.mask)
    h = grid.dx / 2
    occupied(ix, iy, iz) =
        1 <= ix <= nx && 1 <= iy <= ny && 1 <= iz <= nz && grid.mask[ix, iy, iz]
    @inbounds for ix in 1:nx, iy in 1:ny, iz in 1:nz
        grid.mask[ix, iy, iz] || continue
        x0, x1 = grid.x[ix] - h, grid.x[ix] + h
        y0, y1 = grid.y[iy] - h, grid.y[iy] + h
        z0, z1 = grid.z[iz] - h, grid.z[iz] + h
        occupied(ix + 1, iy, iz) || _add_quad_as_triangles!(vertices, faces,
            (x1, y0, z0), (x1, y1, z0), (x1, y1, z1), (x1, y0, z1))
        occupied(ix - 1, iy, iz) || _add_quad_as_triangles!(vertices, faces,
            (x0, y0, z0), (x0, y0, z1), (x0, y1, z1), (x0, y1, z0))
        occupied(ix, iy + 1, iz) || _add_quad_as_triangles!(vertices, faces,
            (x0, y1, z0), (x0, y1, z1), (x1, y1, z1), (x1, y1, z0))
        occupied(ix, iy - 1, iz) || _add_quad_as_triangles!(vertices, faces,
            (x0, y0, z0), (x1, y0, z0), (x1, y0, z1), (x0, y0, z1))
        occupied(ix, iy, iz + 1) || _add_quad_as_triangles!(vertices, faces,
            (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1))
        occupied(ix, iy, iz - 1) || _add_quad_as_triangles!(vertices, faces,
            (x0, y0, z0), (x0, y1, z0), (x1, y1, z0), (x1, y0, z0))
    end
    return SurfaceMesh(vertices, faces)
end

function _eps_rgb(eps_value, emin, emax)
    span = max(emax - emin, eps(Float64))
    t = clamp((real(eps_value) - emin) / span, 0, 1)
    if t < 0.5
        u = 2 * t
        return (round(Int, 52 + 30u), round(Int, 123 + 80u), round(Int, 180 - 90u))
    else
        u = 2 * t - 1
        return (round(Int, 82 + 170u), round(Int, 203 - 70u), round(Int, 90 - 40u))
    end
end

function _voxel_boundary_mesh_with_eps(grid::VoxelGrid; cutaway=false,
        cut_axis=:x, cut_position=0.0)
    vertices = Point3[]
    faces = NTuple{3,Int}[]
    face_eps = ComplexF64[]
    nx, ny, nz = size(grid.mask)
    h = grid.dx / 2
    function selected(ix, iy, iz)
        1 <= ix <= nx && 1 <= iy <= ny && 1 <= iz <= nz || return false
        grid.mask[ix, iy, iz] || return false
        cutaway || return true
        cut_axis == :x && return grid.x[ix] <= cut_position
        cut_axis == :y && return grid.y[iy] <= cut_position
        cut_axis == :z && return grid.z[iz] <= cut_position
        throw(ArgumentError("cut_axis must be :x, :y, or :z"))
    end
    @inbounds for ix in 1:nx, iy in 1:ny, iz in 1:nz
        selected(ix, iy, iz) || continue
        eps_value = grid.epsilon[ix, iy, iz]
        x0, x1 = grid.x[ix] - h, grid.x[ix] + h
        y0, y1 = grid.y[iy] - h, grid.y[iy] + h
        z0, z1 = grid.z[iz] - h, grid.z[iz] + h
        selected(ix + 1, iy, iz) || _add_quad_as_triangles!(vertices, faces, face_eps,
            eps_value, (x1, y0, z0), (x1, y1, z0), (x1, y1, z1), (x1, y0, z1))
        selected(ix - 1, iy, iz) || _add_quad_as_triangles!(vertices, faces, face_eps,
            eps_value, (x0, y0, z0), (x0, y0, z1), (x0, y1, z1), (x0, y1, z0))
        selected(ix, iy + 1, iz) || _add_quad_as_triangles!(vertices, faces, face_eps,
            eps_value, (x0, y1, z0), (x0, y1, z1), (x1, y1, z1), (x1, y1, z0))
        selected(ix, iy - 1, iz) || _add_quad_as_triangles!(vertices, faces, face_eps,
            eps_value, (x0, y0, z0), (x1, y0, z0), (x1, y0, z1), (x0, y0, z1))
        selected(ix, iy, iz + 1) || _add_quad_as_triangles!(vertices, faces, face_eps,
            eps_value, (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1))
        selected(ix, iy, iz - 1) || _add_quad_as_triangles!(vertices, faces, face_eps,
            eps_value, (x0, y0, z0), (x0, y1, z0), (x1, y1, z0), (x1, y0, z0))
    end
    return SurfaceMesh(vertices, faces), face_eps
end

"""
    plot_voxels3d(path, grid)

Write a shaded 3D SVG rendering of the occupied boundary voxels.
"""
function plot_voxels3d(path::AbstractString, grid::VoxelGrid; title="VoxelGrid 3D",
        base_color=(96, 156, 123), material_colors=true, cutaway=false,
        cut_axis=:x, cut_position=0.0, stroke_width=0.25, kwargs...)
    if material_colors
        mesh, face_eps = _voxel_boundary_mesh_with_eps(grid; cutaway=cutaway,
            cut_axis=cut_axis, cut_position=cut_position)
        isempty(face_eps) && return _render_mesh3d(path, mesh; title=title,
            base_color=base_color, stroke_width=stroke_width, kwargs...)
        emin, emax = minimum(real.(face_eps)), maximum(real.(face_eps))
        colors = [_eps_rgb(eps_value, emin, emax) for eps_value in face_eps]
        return _render_colored_mesh3d(path, mesh, colors; title=title,
            stroke_width=stroke_width, kwargs...)
    end
    return _render_mesh3d(path, _voxel_boundary_mesh(grid); title=title,
        base_color=base_color, stroke_width=stroke_width, kwargs...)
end

"""
    plot_dielectric(path, model; frequencies, temperature)

Write an SVG chart of real and imaginary relative permittivity.
"""
function plot_dielectric(path::AbstractString, model::AbstractDielectricModel;
        frequencies=10.0 .^ range(6, 11; length=80), temperature=293.15,
        width=620, height=360, title="Dielectric response")
    _ensure_parent(path)
    fs = collect(Float64.(frequencies))
    eps_values = [epsilon(model, f, temperature) for f in fs]
    real_values = real.(eps_values)
    imag_values = imag.(eps_values)
    values = vcat(real_values, imag_values)
    ymin, ymax = minimum(values), maximum(values)
    isapprox(ymin, ymax; atol=eps(Float64)) && (ymin -= 1; ymax += 1)
    xmin, xmax = log10(first(fs)), log10(last(fs))
    left, right, top, bottom = 58.0, 20.0, 34.0, 42.0
    plotw = width - left - right
    ploth = height - top - bottom
    xmap(f) = left + (log10(f) - xmin) / (xmax - xmin) * plotw
    ymap(y) = top + (ymax - y) / (ymax - ymin) * ploth
    function polyline(vals)
        return join(["$(xmap(fs[i])),$(ymap(vals[i]))" for i in eachindex(fs)], " ")
    end
    open(path, "w") do io
        println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
        println(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"$width\" height=\"$height\" viewBox=\"0 0 $width $height\">")
        println(io, "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>")
        println(io, "<text x=\"12\" y=\"22\" font-family=\"Arial, sans-serif\" font-size=\"14\" font-weight=\"bold\">$(_xml_escape(title))</text>")
        println(io, "<line x1=\"$left\" y1=\"$(top + ploth)\" x2=\"$(left + plotw)\" y2=\"$(top + ploth)\" stroke=\"#333\"/>")
        println(io, "<line x1=\"$left\" y1=\"$top\" x2=\"$left\" y2=\"$(top + ploth)\" stroke=\"#333\"/>")
        println(io, "<polyline points=\"$(polyline(real_values))\" fill=\"none\" stroke=\"#2a9d8f\" stroke-width=\"2\"/>")
        println(io, "<polyline points=\"$(polyline(imag_values))\" fill=\"none\" stroke=\"#e76f51\" stroke-width=\"2\"/>")
        println(io, "<text x=\"$(left + 6)\" y=\"$(top + 16)\" font-family=\"Arial, sans-serif\" font-size=\"12\" fill=\"#2a9d8f\">real(eps)</text>")
        println(io, "<text x=\"$(left + 92)\" y=\"$(top + 16)\" font-family=\"Arial, sans-serif\" font-size=\"12\" fill=\"#e76f51\">imag(eps)</text>")
        println(io, "<text x=\"$(left + plotw / 2 - 40)\" y=\"$(height - 10)\" font-family=\"Arial, sans-serif\" font-size=\"12\">log10 frequency [Hz]</text>")
        println(io, "</svg>")
    end
    return path
end
