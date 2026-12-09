# One-command custom system image with CircuitDynamics and the command-line tool's
# workload compiled in, for LTspice-like start-up of `app/circuitdynamics-sim.jl`:
#
#   julia --startup-file=no app/build_sysimage.jl [--output=FILE] [--env=NAME] [--cpu-target=TARGET]
#   julia -J app/build/circuitdynamics.dylib --startup-file=no --project=. app/circuitdynamics-sim.jl circuit.cir
#
# PackageCompiler is not a dependency of CircuitDynamics: this script installs it
# into a separate shared environment (`@circuitdynamics-build` by default,
# `--env=NAME` to change it) and builds the image for this checkout's project.
# The default output is app/build/circuitdynamics.<dlext>; `--cpu-target`
# (default `native`) is passed to PackageCompiler, e.g. `generic` for an image
# that runs on other machines of the same architecture. The image covers the
# package workloads (`src/core/precompile*.jl`) and the command-line tool on
# the representative decks (app/precompile_app.jl), and contains the tool's
# functions. Rebuild it after updating CircuitDynamics, its dependencies or
# the tool: a stale image runs the old code.
using Pkg

const ROOT = normpath(joinpath(@__DIR__, ".."))

function option(name, default)
    k = findfirst(a -> startswith(a, "--$name="), ARGS)
    return k === nothing ? default : String(split(ARGS[k], '='; limit=2)[2])
end

const OUTPUT = abspath(option("output", joinpath(ROOT, "app", "build", "circuitdynamics." * Base.BinaryPlatforms.platform_dlext())))
const BUILD_ENV = option("env", "circuitdynamics-build")
const CPU_TARGET = option("cpu-target", "native")
const JULIA = joinpath(Sys.BINDIR, Base.julia_exename())

if "--help" in ARGS
    println("usage: julia app/build_sysimage.jl [--output=FILE] [--env=NAME] [--cpu-target=TARGET]")
    exit(0)
end

# PackageCompiler from the separate build environment.
Pkg.activate(BUILD_ENV; shared=true)
haskey(Pkg.project().dependencies, "PackageCompiler") || Pkg.add("PackageCompiler")
using PackageCompiler

# The image is built for this checkout's project; make sure it is instantiated.
run(`$(JULIA) --startup-file=no --project=$(ROOT) -e "using Pkg; Pkg.instantiate()"`)

mkpath(dirname(OUTPUT))
# The workload (app/precompile_app.jl) runs in a traced process; its precompile
# statements, including Base methods, are compiled into the image. The
# command-line tool's own functions are defined in `Main` by the
# image-building process itself (`script`) and compiled there for the usual
# output streams (a terminal, a file, a pipe). The script does not run
# simulations: native library state (factorizations, FFT plans) must not be
# created in the image-building process.
build = mkpath(joinpath(ROOT, "app", "build"))
script = joinpath(build, "sysimage_cli.jl")
write(script, """
    include($(repr(joinpath(@__DIR__, "circuitdynamics-sim.jl"))))
    precompile(main, (Vector{String},))
    precompile(parse_cli, (Vector{String},))
    precompile(numbers, (String,))
    for io in (Base.TTY, IOStream, Base.PipeEndpoint, IOBuffer)
        precompile(simulate, (io, String, Dict{String,String}))
        precompile(write_table, (io, Vector{String}, Vector{Vector{Float64}}))
    end
    """)
t = @elapsed create_sysimage(["CircuitDynamics"]; sysimage_path=OUTPUT, project=ROOT, cpu_target=CPU_TARGET,
    precompile_execution_file=joinpath(@__DIR__, "precompile_app.jl"), script)

check = `$(JULIA) -J $(OUTPUT) --startup-file=no --project=$(ROOT) -e "print(@elapsed using CircuitDynamics)"`
t_using = parse(Float64, readchomp(check))
println("""

System image: $(OUTPUT) ($(round(filesize(OUTPUT) / 2^20; digits=1)) MiB, built in $(round(t / 60; digits=1)) min;
`using CircuitDynamics` with it: $(round(t_using; digits=3)) s). Run the command-line tool with

    julia -J $(OUTPUT) --startup-file=no --project=$(ROOT) $(joinpath(ROOT, "app", "circuitdynamics-sim.jl")) circuit.cir
""")
