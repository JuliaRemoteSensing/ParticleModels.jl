push!(LOAD_PATH, dirname(@__DIR__))

using Documenter
using ParticleModels

makedocs(;
    sitename="ParticleModels.jl",
    modules=[ParticleModels],
    pages=[
        "Home" => "index.md",
        "Geometry" => "geometry.md",
        "Dielectrics" => "dielectrics.md",
        "Mixing" => "mixing.md",
        "Media" => "media.md",
        "Adapters" => "adapters.md",
        "Validation" => "validation.md",
        "Examples" => "examples.md",
        "API Reference" => "api.md",
    ],
)
