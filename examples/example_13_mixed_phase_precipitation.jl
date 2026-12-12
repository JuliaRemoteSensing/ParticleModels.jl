using ParticleModels

const OUT = joinpath(@__DIR__, "output", "mixed_phase_precipitation")
const FREQUENCY = 10e9
const TEMPERATURE = 273.15
const DX = 60e-6

mkpath(OUT)

crystal = DendriteSnowflake(1.5e-3; core_radius=0.27e-3, thickness=0.24e-3)
dry = lattice_melt_particle(crystal; dx=DX, melt_fraction=0)
wet = lattice_melt_particle(dry.shape; dx=DX, melt_fraction=0.10, seed=7)
rimed = rimed_snow_particle(dry.shape; dx=DX, rime_voxels=300, seed=7)
hail = melting_hail_particle(3e-3; melt_fraction=0.20)

for (name, particle, dx) in (("dry_dendrite", dry, DX),
        ("melting_dendrite", wet, DX), ("rimed_dendrite", rimed, DX),
        ("water_coated_hail", hail, 0.12e-3))
    grid = voxelize(particle; dx, frequency=FREQUENCY, temperature=TEMPERATURE)
    plot_voxels3d(joinpath(OUT, name * ".svg"), grid; title="",
        cutaway=name == "water_coated_hail", camera=(0.55, -1.2, 1.6),
        width=570, stroke_width=0)
    dda = export_adda(joinpath(OUT, name * ".geom"), particle;
        dx, frequency=FREQUENCY, temperature=TEMPERATURE)
    fdtd = to_fdtd_grid(particle; dx, frequency=FREQUENCY, temperature=TEMPERATURE)
    @assert length(dda.indices) == count(fdtd.mask) == count(grid.mask)
    println(name, ": ", count(grid.mask), " occupied cells, ",
        length(fdtd.materials), " materials, ", particle.metadata)
end

if "--iitm" in ARGS
    import TransitionMatrices

    # Coarse quadrature here checks solver dispatch and finite output.
    wavelength = 299792458 / FREQUENCY
    for p in (wet, hail)
        shape = to_transition_matrices_shape(p;
            frequency=FREQUENCY, temperature=TEMPERATURE)
        # March through the water shell, starting from the homogeneous ice seed.
        solver = p === hail ?
            TransitionMatrices.IITM(3, 48, 16, 16; rₘᵢₙ=p.medium.core_radius) :
            TransitionMatrices.IITM(3, 16, 32, 40)
        t = TransitionMatrices.transition_matrix(shape, wavelength, solver)
        csca = TransitionMatrices.scattering_cross_section(t, wavelength)
        @assert isfinite(csca) && csca > 0
        println(p.metadata[:model], " IITM Csca (m^2): ", csca)
        if p === hail
            @assert shape isa TransitionMatrices.CoreShellShape
            k = 2pi / wavelength
            exact = TransitionMatrices.MieTransitionMatrix{ComplexF64,3}(
                k * p.medium.core_radius, k * p.shape.radius, shape.inner.m, shape.outer.m)
            for (name, observable) in (("Csca", TransitionMatrices.scattering_cross_section),
                    ("Cext", TransitionMatrices.extinction_cross_section))
                reference = observable(exact, wavelength)
                relative = abs(observable(t, wavelength) / reference - 1)
                println("Water-coated hail ", name, " relative error vs Mie: ", relative)
                @assert relative < 2e-4
            end
        end
    end
end

println("Artifacts: ", OUT)
