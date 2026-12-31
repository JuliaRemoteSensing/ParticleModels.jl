push!(LOAD_PATH, dirname(@__DIR__))

using Documenter
using ParticleModels

DocMeta.setdocmeta!(ParticleModels, :DocTestSetup, :(using ParticleModels); recursive=true)

makedocs(;
    sitename="ParticleModels.jl",
    modules=[ParticleModels],
    checkdocs=:exports,
    build=get(ENV, "DOCUMENTER_BUILD_DIR", "build"),
    pages=[
        "Home" => "index.md",
        "Geometry" => "geometry.md",
        "Dielectrics" => "dielectrics.md",
        "Mixing" => "mixing.md",
        "Media" => "media.md",
        "Mixed-Phase Precipitation" => "precipitation_models.md",
        "Basilisk CFD" => "basilisk.md",
        "Adapters" => "adapters.md",
        "Validation" => "validation.md",
        "Examples" => "examples.md",
        "API Reference" => "api.md",
    ],
)

if get(ENV, "DOCUMENTER_SKIP_DEPLOY", "false") != "true"
    deploydocs(;
        repo="github.com/JuliaRemoteSensing/ParticleModels.jl.git",
        devbranch="main",
    )
end
