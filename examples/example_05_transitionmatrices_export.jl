using ParticleModels

particles = [
    Particle(Sphere(0.5e-3), HomogeneousMedium(80.0 - 8.0im);
        metadata=Dict(:name => "water sphere")),
    Particle(Spheroid(0.8e-3, 0.5e-3), HomogeneousMedium(80.0 - 8.0im);
        metadata=Dict(:name => "oblate raindrop proxy")),
    Particle(Ellipsoid(0.9e-3, 0.7e-3, 0.5e-3), HomogeneousMedium(3.17 - 0.003im);
        metadata=Dict(:name => "ice ellipsoid")),
]

for p in particles
    input = to_transition_matrices(p; frequency=10e9, temperature=273.15)
    println(p.metadata[:name], ": ", input)
end
