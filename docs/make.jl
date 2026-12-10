using Documenter
using CircuitDynamics
using RFNetworks
using SuperconductingDevices

include(joinpath(@__DIR__, "api_groups.jl"))
include(joinpath(@__DIR__, "seo.jl"))
using .DocumentationSEO: CANONICAL_URL, SITE_DESCRIPTION, HTML_SIZE_LIMIT,
    write_api_redirects, write_crawler_files, write_icon_links

const PRETTY_URLS = get(ENV, "CI", "false") == "true"

# TikZ block diagrams (requires TikzPictures.jl, which bundles a TeX engine)
include(joinpath(@__DIR__, "diagrams", "build.jl"))

DocMeta.setdocmeta!(CircuitDynamics, :DocTestSetup, :(using CircuitDynamics); recursive=true)
DocMeta.setdocmeta!(RFNetworks, :DocTestSetup, :(using CircuitDynamics); recursive=true)
DocMeta.setdocmeta!(SuperconductingDevices, :DocTestSetup,
    :(using CircuitDynamics, SuperconductingDevices); recursive=true)

makedocs(;
    modules=[CircuitDynamics, RFNetworks, SuperconductingDevices],
    sitename="CircuitDynamics.jl",
    authors="CircuitDynamics.jl contributors",
    format=Documenter.HTML(;
        prettyurls=PRETTY_URLS,
        canonical=CANONICAL_URL,
        description=SITE_DESCRIPTION,
        edit_link=nothing,
        repolink=nothing,
        assets=[
            Documenter.asset("assets/favicon.ico", class=:ico, islocal=true,
                attributes=Dict(:sizes => "16x16 32x32")),
            Documenter.asset("assets/api-redirects.js", islocal=true),
        ],  # assets/logo.svg is the sidebar logo
        size_threshold=HTML_SIZE_LIMIT,
        size_threshold_warn=200 * 1024,
        search_size_threshold_warn=768 * 1024,
    ),
    repo=Documenter.Remotes.GitHub("CircuitDynamics", "CircuitDynamics.jl"),
    pages=[
        "Home" => "index.md",
        "Getting started" => "getting-started.md",
        "Tutorials" => [
            "Overview" => "examples.md",
            "RC low-pass: DC, AC and transient" => "examples/rc-lowpass.md",
            "LC tuning with forward-mode AD" => "examples/lc-forward-ad.md",
            "Diode harmonic balance" => "examples/diode-harmonic-balance.md",
            "Custom stateful device" => "examples/custom-device.md",
            "Authoring a constitutive model" => "examples/constitutive-model.md",
            "Cryogenic thermal noise" => "examples/cryogenic-noise.md",
            "Validation studies" => "examples/validation-studies.md",
        ],
        "Analyses" => [
            "Overview" => "analyses.md",
            "Transient analysis" => "transient.md",
            "Harmonic balance" => "harmonic-balance.md",
            "JosephsonCircuits HB backend" => "josephson-backend.md",
            "Noise analysis" => "noise.md",
            "RF networks and vector fitting" => "rf-networks.md",
            "Model reduction and output selection" => "reduction.md",
        ],
        "Defining models" => [
            "Overview" => "models.md",
            "Architecture" => "architecture.md",
            "SPICE decks" => "spice.md",
            "Julia netlists and hierarchy" => "netlists.md",
            "Devices" => "devices.md",
            "Model catalog" => "catalog.md",
            "Optional integrations" => "integrations.md",
        ],
        "SuperconductingDevices.jl" => [
            "Overview" => "superconducting.md",
            "Superconducting nanowires" => "nanowires.md",
            "API reference" => "api/nanowires.md",
        ],
        "Performance" => [
            "Performance overview" => "performance.md",
            "Comparison with LTspice" => "benchmarks.md",
            "Speeding up simulations" => "optimization.md",
        ],
        "Companion packages" => "companions.md",
        "API reference" => [
            "API overview" => "api.md",
            "SPICE decks and waveform files" => "api/spice.md",
            "Netlists and hierarchy" => "api/netlists.md",
            "Models, devices and assembly" => "api/models.md",
            "Source waveforms" => "api/source-waveforms.md",
            "DC and AC analyses" => "api/dc-ac.md",
            "Transient analyses and events" => "api/transient.md",
            "Harmonic balance" => "api/harmonic-balance.md",
            "Observables and sweeps" => "api/observables.md",
            "Numerical core" => "api/numerical-core.md",
            "Reduction and compiled ports" => "api/reduction.md",
            "RF networks and linear blocks" => "api/rf-networks.md",
            "Noise" => "api/noise.md",
            "Optional integrations" => "api/integrations.md",
            "Errors" => "api/errors.md",
        ],
        "References" => "references.md",
    ],
    checkdocs=:exports,
    warnonly=[:missing_docs, :cross_references],
)

write_api_redirects(joinpath(@__DIR__, "build"); prettyurls=PRETTY_URLS)
write_crawler_files(joinpath(@__DIR__, "build"); prettyurls=PRETTY_URLS)
write_icon_links(joinpath(@__DIR__, "build"))

if get(ENV, "DOCS_DEPLOY", "true") == "true"
    deploydocs(;
        repo="github.com/CircuitDynamics/CircuitDynamics.jl",
        devbranch="main",
        devurl="dev",
        versions=["stable" => "v^", "v#.#", "dev" => "dev"],
    )
end
