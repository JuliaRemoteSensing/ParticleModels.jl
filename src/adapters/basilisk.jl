const _BASILISK_FILES = normpath(joinpath(@__DIR__, "..", "..", "solvers", "basilisk"))
const _BASILISK_IMAGE = "particlemodels-basilisk:raindrop-v1"
const _RAINDROP_SAMPLE = NamedTuple{(:time_s, :volume_m3, :center_z_m, :velocity_z_m_s),
    NTuple{4,Float64}}

"""
    BasiliskRaindropResult

Result of [`simulate_raindrop`](@ref). Fields are `directory`, `backend`,
`history` (time, liquid volume, axial centroid and mean axial velocity in SI
units), and `shape` (a [`CFDRaindrop`](@ref) or `nothing` when the geometry
cannot be represented by a radial profile). `profile_volume_error` compares
the reconstructed and VOF volumes and is `nothing` for an invalid profile.
Raw facets, profile, input settings and solver log remain in `directory`.
"""
struct BasiliskRaindropResult
    directory::String
    backend::Symbol
    history::Vector{_RAINDROP_SAMPLE}
    shape::Union{Nothing,CFDRaindrop}
    profile_volume_error::Union{Nothing,Float64}
end

function _basilisk_qcc(qcc)
    qcc === nothing || return Sys.which(qcc)
    src = get(ENV, "BASILISK", "")
    if !isempty(src)
        found = Sys.which(abspath(joinpath(src, "qcc")))
        found === nothing || return found
    end
    return Sys.which("qcc")
end

function _basilisk_engine(backend::Symbol)
    engine = Sys.which(String(backend))
    engine === nothing && return nothing
    if backend === :docker
        cmd = `$engine info --format $("{{.OSType}}")`
        probe = pipeline(ignorestatus(cmd); stderr=devnull)
        return strip(read(probe, String)) == "linux" ? engine : nothing
    end
    return success(pipeline(`$engine info`; stdout=devnull, stderr=devnull)) ? engine : nothing
end

function _checked_basilisk_engine(backend)
    backend in (:docker, :podman) || throw(ArgumentError("engine must be :docker or :podman"))
    path = _basilisk_engine(backend)
    path === nothing && throw(ArgumentError("start $backend with Linux containers and make its CLI available in PATH"))
    return path
end

"""
    build_basilisk_image(; engine=:docker, image="particlemodels-basilisk:raindrop-v1",
                        source_sha256=nothing)

Build the optional Linux container locally with Docker or Podman. It downloads
the official Basilisk source snapshot and records its SHA-256 in the image.
Supply `source_sha256` to require a specific snapshot. No prebuilt Basilisk image
is required or pulled from a registry.
"""
function build_basilisk_image(; engine::Symbol=:docker, image::AbstractString=_BASILISK_IMAGE,
        source_sha256::Union{Nothing,AbstractString}=nothing)
    path = _checked_basilisk_engine(engine)
    args = String[]
    if source_sha256 !== nothing
        occursin(r"\A[0-9a-fA-F]{64}\z", source_sha256) ||
            throw(ArgumentError("source_sha256 must be a 64-digit hexadecimal hash"))
        append!(args, ["--build-arg", "BASILISK_SHA256=$(lowercase(source_sha256))"])
    end
    run(`$path build --tag $image $args $_BASILISK_FILES`)
    return String(image)
end

_basilisk_wsl_options(distribution) =
    distribution === nothing ? String[] : ["--distribution", String(distribution)]

function _basilisk_backend(backend, qcc, distribution)
    backend in (:auto, :native, :docker, :podman, :wsl) ||
        throw(ArgumentError("backend must be :auto, :native, :docker, :podman or :wsl"))
    if backend === :native || (backend === :auto && !Sys.iswindows())
        path = _basilisk_qcc(qcc)
        path === nothing || return (:native, path)
        backend === :native && throw(ArgumentError("Basilisk qcc was not found; set BASILISK or pass qcc"))
    end
    if backend === :auto
        for engine in (:docker, :podman)
            path = _basilisk_engine(engine)
            path === nothing || return (engine, path)
        end
        if Sys.iswindows()
            wsl = Sys.which("wsl.exe")
            if wsl !== nothing
                distro = _basilisk_wsl_options(distribution)
                compiler = qcc === nothing ? "qcc" : qcc
                probe = `$wsl $distro --exec /bin/sh -c $("command -v \"\$1\"") sh $compiler`
                success(pipeline(probe; stdout=devnull, stderr=devnull)) && return (:wsl, wsl)
            end
        end
        throw(ArgumentError("no Basilisk backend found: start Docker or Podman, install native qcc, or use backend=:wsl with qcc in WSL"))
    end
    if backend === :wsl
        Sys.iswindows() || throw(ArgumentError("backend=:wsl is only for Windows hosts"))
        wsl = Sys.which("wsl.exe")
        wsl === nothing && throw(ArgumentError("wsl.exe was not found"))
        return (:wsl, wsl)
    end
    return (backend, _checked_basilisk_engine(backend))
end

function _basilisk_commands(backend, path, directory, qcc, distribution, image, build_image)
    if backend === :native
        exe = Sys.iswindows() ? "raindrop.exe" : "raindrop"
        return [Cmd(`$path -O2 raindrop.c -o $exe -lm`; dir=directory),
            Cmd(`$(joinpath(directory, exe))`; dir=directory)]
    elseif backend === :wsl
        distro = _basilisk_wsl_options(distribution)
        # Start in the Windows job folder, which WSL resolves to its mounted path.
        compiler = qcc === nothing ? "qcc" : qcc
        return [Cmd(`$path $distro --exec $compiler -O2 raindrop.c -o raindrop -lm`; dir=directory),
            Cmd(`$path $distro --exec ./raindrop`; dir=directory)]
    end
    occursin(',', directory) && throw(ArgumentError("container output directory must not contain a comma"))
    if !success(pipeline(`$path image inspect $image`; stdout=devnull, stderr=devnull))
        build_image && image == _BASILISK_IMAGE ||
            throw(ArgumentError("container image $image not found locally; call build_basilisk_image or provide an existing image"))
        build_basilisk_image(; engine=backend, image=image)
    end
    id = if Sys.islinux() && backend === :docker
        ["--user", "$(ccall(:getuid, Cuint, ())):$(ccall(:getgid, Cuint, ()))"]
    elseif Sys.islinux() && backend === :podman && !iszero(ccall(:getuid, Cuint, ()))
        ["--userns=keep-id"]
    else
        String[]
    end
    mount = "type=bind,source=$directory,target=/work"
    script = "if [ -f /opt/basilisk.sha256 ]; then cat /opt/basilisk.sha256; fi; qcc -O2 raindrop.c -o raindrop -lm; ./raindrop"
    return [`$path run --rm --pull=never --network=none $id --mount $mount --workdir /work $image sh -ec $script`]
end

function _basilisk_csv(path, header, ::Val{N}) where {N}
    lines = readlines(path)
    !isempty(lines) && first(lines) == header || error("invalid Basilisk header in $path")
    return map(@view(lines[2:end])) do line
        cols = split(line, ',')
        length(cols) == N || error("invalid Basilisk row in $path: $line")
        return ntuple(i -> parse(Float64, cols[i]), Val(N))
    end
end

function _read_basilisk_result(directory, backend, duration, angles)
    raw = _basilisk_csv(joinpath(directory, "history.csv"),
        "time_s,volume_m3,center_z_m,velocity_z_m_s", Val(4))
    history = _RAINDROP_SAMPLE[_RAINDROP_SAMPLE(x) for x in raw]
    length(history) >= 2 && iszero(first(history).time_s) &&
        isapprox(last(history).time_s, duration; rtol=1e-10) &&
        all(s -> all(isfinite, s) && s.volume_m3 > 0, history) &&
        all(i -> history[i - 1].time_s < history[i].time_s, 2:length(history)) ||
        error("incomplete or invalid Basilisk history in $directory")

    filesize(joinpath(directory, "interface_facets.dat")) > 0 ||
        error("empty Basilisk interface in $directory")
    rows = _basilisk_csv(joinpath(directory, "profile.csv"), "theta_rad,radius_m", Val(2))
    length(rows) == angles && all(j -> isapprox(rows[j][1], π * (j - 1) / (angles - 1);
        atol=1e-12, rtol=0), eachindex(rows)) || error("invalid Basilisk angle grid in $directory")
    r = last.(rows)
    if !all(x -> isfinite(x) && x > 0, r)
        return BasiliskRaindropResult(directory, backend, history, nothing, nothing)
    end
    shape = CFDRaindrop(r)
    liquid_volume = last(history).volume_m3
    err = abs(volume(shape) / liquid_volume - 1)
    return BasiliskRaindropResult(directory, backend, history, err <= 0.05 ? shape : nothing, err)
end

"""
    simulate_raindrop(diameter_m; duration_s=0.02, maxlevel=9, domain_diameters=12,
        initial_axis_ratio=1, gravity=9.80665, rho_water=998.2, rho_air=1.204,
        mu_water=1.002e-3, mu_air=1.81e-5, surface_tension=0.0728,
        samples=21, profile_angles=181, output_dir=pwd(), backend=:auto,
        qcc=nothing, wsl_distribution=nothing, image="particlemodels-basilisk:raindrop-v1",
        build_image=true)

Run a transient, axisymmetric, initially stationary water drop in air with
Basilisk's two-phase VOF solver. Inputs are in SI units, except grid levels,
counts, the domain side length in initial diameters, and the initial axial to
equatorial semiaxis ratio. `samples` sets the target number of history samples
(at the first timestep at or after each target, plus the exact final time).

The native backend needs Basilisk `qcc`. Windows can use Docker/Podman or an
existing WSL distro (`qcc` in its PATH or a Linux path passed as `qcc`). The
default container is built on first use when needed. Each run creates a unique
subdirectory of `output_dir`, retaining input, logs and interface data. Return
a [`BasiliskRaindropResult`](@ref); see [`raindrop_snapshot`](@ref) for conversion.
"""
function simulate_raindrop(diameter_m::Real; duration_s::Real=0.02, maxlevel::Int=9,
        domain_diameters::Real=12, initial_axis_ratio::Real=1, gravity::Real=9.80665,
        rho_water::Real=998.2, rho_air::Real=1.204, mu_water::Real=1.002e-3,
        mu_air::Real=1.81e-5, surface_tension::Real=0.0728, samples::Int=21,
        profile_angles::Int=181, output_dir::AbstractString=pwd(), backend::Symbol=:auto,
        qcc::Union{Nothing,AbstractString}=nothing,
        wsl_distribution::Union{Nothing,AbstractString}=nothing,
        image::AbstractString=_BASILISK_IMAGE, build_image::Bool=true)
    d = _require_positive("diameter_m", diameter_m)
    duration = _require_positive("duration_s", duration_s)
    7 <= maxlevel <= 13 || throw(ArgumentError("maxlevel must be between 7 and 13"))
    domain = _require_positive("domain_diameters", domain_diameters)
    ratio = _require_positive("initial_axis_ratio", initial_axis_ratio)
    domain >= 6 && 0.5 <= ratio <= 2 ||
        throw(ArgumentError("use domain_diameters ≥ 6 and 0.5 ≤ initial_axis_ratio ≤ 2"))
    (2^maxlevel / domain) * min(1, ratio) / cbrt(ratio) >= 8 ||
        throw(ArgumentError("use at least 8 finest cells across the shortest initial diameter"))
    g = Float64(gravity)
    isfinite(g) && g >= 0 || throw(ArgumentError("gravity must be finite and nonnegative"))
    rw = _require_positive("rho_water", rho_water)
    ra = _require_positive("rho_air", rho_air)
    rw > ra || throw(ArgumentError("rho_water must exceed rho_air"))
    mw = _require_positive("mu_water", mu_water)
    ma = _require_positive("mu_air", mu_air)
    sigma = _require_positive("surface_tension", surface_tension)
    2 <= samples <= 10001 || throw(ArgumentError("samples must be between 2 and 10001"))
    9 <= profile_angles <= 2049 || throw(ArgumentError("profile_angles must be between 9 and 2049"))

    mode, path = _basilisk_backend(backend, qcc, wsl_distribution)
    directory = mktempdir(realpath(mkpath(output_dir)); prefix="basilisk-raindrop-", cleanup=false)
    cp(joinpath(_BASILISK_FILES, "raindrop.c"), joinpath(directory, "raindrop.c"))
    open(joinpath(directory, "settings.txt"), "w") do io
        println(io, join((d, duration, maxlevel, domain, ratio, g, rw, ra, mw, ma, sigma,
            samples, profile_angles), ' '))
    end
    commands = _basilisk_commands(mode, path, directory, qcc, wsl_distribution, image, build_image)
    logfile = joinpath(directory, "solver.log")
    open(logfile, "w") do io
        for cmd in commands
            println(io, cmd)
            flush(io)
            ok = try
                success(pipeline(cmd; stdout=io, stderr=io))
            catch err
                err isa Base.IOError || rethrow()
                println(io, sprint(showerror, err))
                false
            end
            ok || error("Basilisk $mode command failed; see $logfile")
        end
    end
    return _read_basilisk_result(directory, mode, duration, profile_angles)
end

"""
    raindrop_snapshot(result::BasiliskRaindropResult; water=water_permittivity())

Return the final CFD shape centered at its liquid centroid as a homogeneous
water [`Particle`](@ref), ready for mesh, ADDA, FDTD, or TransitionMatrices
conversion. Throws if the run has no usable star-shaped profile.
"""
function raindrop_snapshot(result::BasiliskRaindropResult;
        water::AbstractDielectricModel=water_permittivity())
    shape = result.shape
    shape === nothing && throw(ArgumentError("no usable radial profile; inspect the raw interface in $(result.directory)"))
    final = last(result.history)
    return Particle(shape, HomogeneousMedium(water); metadata=Dict(
        :shape_model => :basilisk_raindrop, :cfd_time_s => final.time_s,
        :cfd_center_z_m => final.center_z_m, :cfd_volume_m3 => final.volume_m3))
end
