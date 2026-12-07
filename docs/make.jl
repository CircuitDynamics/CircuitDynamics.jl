using Documenter
using CircuitDynamics

include(joinpath(@__DIR__, "api_groups.jl"))

# TikZ block diagrams (needs TikzPictures.jl, which bundles a TeX engine)
include(joinpath(@__DIR__, "diagrams", "build.jl"))

DocMeta.setdocmeta!(CircuitDynamics, :DocTestSetup, :(using CircuitDynamics); recursive=true)

makedocs(;
    modules=[CircuitDynamics],
    sitename="CircuitDynamics.jl",
    authors="CircuitDynamics.jl contributors",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://itstorque.github.io/CircuitDynamics.jl/stable",
        edit_link=nothing,
        repolink=nothing,
        assets=[Documenter.asset("assets/favicon.ico", class=:ico, islocal=true)],  # assets/logo.svg is the sidebar logo
        size_threshold=1_000_000,
        size_threshold_warn=600_000,
    ),
    repo=Documenter.Remotes.GitHub("itstorque", "CircuitDynamics.jl"),
    pages=[
        "Home" => "index.md",
        "Architecture" => "architecture.md",
        "Defining models" => "models.md",
        "Analyses" => "analyses.md",
        "Examples" => "examples.md",
        "Performance" => "performance.md",
        "Companion packages" => "companions.md",
        "API reference" => "api.md",
        "References" => "references.md",
    ],
    checkdocs=:exports,
    warnonly=[:missing_docs, :cross_references],
)

deploydocs(; repo="github.com/itstorque/CircuitDynamics.jl", devbranch="main")
