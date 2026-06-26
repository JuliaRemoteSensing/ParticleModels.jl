@testset "hydrometeor aggregates" begin
    aggregate = SnowAggregate(; monomer_count=6, monomer_radius=0.15,
        cluster_radius=0.8, seed=12)
    @test contains(aggregate, 0.0, 0.0, 0.0)
    @test volume(aggregate) > 0
    @test !isempty(to_mesh(aggregate; resolution=:low).faces)

    melting_shape = MeltingSnowflake(aggregate; melt_fraction=0.35)
    @test volume(melting_shape) == volume(aggregate)

    medium = MeltingParticleMedium(; ice_fraction=0.55, water_fraction=0.25,
        air_fraction=0.20, mixing_model=LooyengaMixing())
    eps_value = epsilon_at(medium, 0.0, 0.0, 0.0, 10e9, 263.15)
    @test real(eps_value) > 1

    shell = MeltingParticleMedium(; water_shell=true, shell_radius=0.5)
    @test epsilon_at(shell, 1.0, 0.0, 0.0, 10e9, 263.15) == 80.0 - 8.0im

    layered = TwoLayerMeltingSnowMedium(; core=3.0 + 0im, shell=20.0 - 2.0im,
        core_radius_fraction=0.5, outer_radius=1.0)
    @test epsilon_at(layered, 0.1, 0.0, 0.0, 10e9, 263.15) == 3.0 + 0im
    @test epsilon_at(layered, 0.8, 0.0, 0.0, 10e9, 263.15) == 20.0 - 2.0im

    multiphase = MultiPhaseMeltingSnowMedium(;
        center_fractions=(0.75, 0.05, 0.20),
        surface_fractions=(0.25, 0.60, 0.15),
        mixing_model=LooyengaMixing())
    @test real(epsilon_at(multiphase, 1.0, 0.0, 0.0, 10e9, 263.15)) >
          real(epsilon_at(multiphase, 0.0, 0.0, 0.0, 10e9, 263.15))
end
