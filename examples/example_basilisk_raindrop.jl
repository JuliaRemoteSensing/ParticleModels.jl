using ParticleModels

out = isempty(ARGS) ? joinpath(pwd(), "results") : ARGS[1]
backend = length(ARGS) < 2 ? :auto : Symbol(ARGS[2])
result = simulate_raindrop(4e-3; output_dir=out, backend=backend,
    qcc=get(ENV, "PARTICLEMODELS_BASILISK_QCC", nothing),
    wsl_distribution=get(ENV, "PARTICLEMODELS_BASILISK_WSL_DISTRO", nothing))
p = raindrop_snapshot(result)
export_obj(joinpath(result.directory, "raindrop.obj"), p.shape; resolution=:high)
plot_particle3d(joinpath(result.directory, "raindrop.svg"), p; resolution=:high,
    title="", base_color=(81, 161, 184), stroke_color="none", camera=(2.8, -3.4, 1.0))
@show result.directory result.profile_volume_error last(result.history)
