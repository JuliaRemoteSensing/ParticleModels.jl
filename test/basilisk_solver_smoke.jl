using ParticleModels, Test

backend = isempty(ARGS) ? :auto : Symbol(ARGS[1])

function check_case(; level, gravity, duration, ratio=1.0)
    result = simulate_raindrop(4e-3; duration_s=duration, maxlevel=level,
        domain_diameters=8, initial_axis_ratio=ratio, gravity=gravity, samples=7,
        output_dir=get(ENV, "PARTICLEMODELS_BASILISK_OUT", tempdir()),
        backend=backend, qcc=get(ENV, "PARTICLEMODELS_BASILISK_QCC", nothing),
        wsl_distribution=get(ENV, "PARTICLEMODELS_BASILISK_WSL_DISTRO", nothing))
    @test length(result.history) >= 5
    @test last(result.history).time_s ≈ duration
    first_volume = first(result.history).volume_m3
    @test first_volume ≈ π / 6 * (4e-3)^3 rtol=0.015
    drift = maximum(s -> abs(s.volume_m3 / first_volume - 1), result.history)
    @test drift < 0.005
    @test result.shape isa CFDRaindrop
    @test result.profile_volume_error < 0.02
    p = raindrop_snapshot(result)
    @test count(to_fdtd_grid(p; dx=2e-4, frequency=10e9).mask) ==
        length(to_dda_dipoles(p; dx=2e-4, frequency=10e9).indices) > 0
    export_obj(joinpath(result.directory, "raindrop.obj"), p.shape; resolution=:high)
    @info "Basilisk validation" level gravity ratio drift result.profile_volume_error result.directory last(result.history)
    return result
end

@testset "Basilisk CFD smoke and refinement" begin
    control = check_case(; level=8, gravity=0.0, duration=0.006)
    @test abs(last(control.history).center_z_m) < 1e-5
    @test abs(last(control.history).velocity_z_m_s) < 0.02
    @test maximum(abs.(control.shape.radii ./ 2e-3 .- 1)) < 0.04

    # An oblate release exercises a nonspherical interface and early acceleration.
    coarse = check_case(; level=8, gravity=9.80665, duration=0.012, ratio=0.85)
    fine = check_case(; level=9, gravity=9.80665, duration=0.012, ratio=0.85)
    c, f = last(coarse.history), last(fine.history)
    @test f.center_z_m < -1e-4
    @test f.velocity_z_m_s < -0.03
    @test c.center_z_m ≈ f.center_z_m rtol=0.05
    @test c.velocity_z_m_s ≈ f.velocity_z_m_s rtol=0.05
    @test maximum(abs.(coarse.shape.radii .- fine.shape.radii)) < 0.04 * 2e-3
    @test maximum(fine.shape.radii) / minimum(fine.shape.radii) > 1.03
end
