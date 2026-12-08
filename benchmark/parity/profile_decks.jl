# Where a warm `run_netlist` of a parity deck spends its time:
# share of profile samples whose stack contains each phase function
# (inclusive; phases can nest, e.g. output work inside TD integration), out of
# the samples inside `run_netlist`.
#
#   OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=. benchmark/parity/profile_decks.jl [case ...]
using CircuitDynamics
using Profile
using Printf

include(joinpath(@__DIR__, "decks.jl"))
using .ParityDecks

const NAMES = isempty(ARGS) ? ["rc_ladder_1000", "rc_ladder_10000", "rc_mesh_32x32", "diode_bridge", "bjt_ce_tran",
    "cmos_ring_21", "cmos_chain_100", "opamp_filter", "buck_hard"] : ARGS

has(fs...) = frames -> any(in(fs), frames)
# Phase => predicate on the set of function names in a sample's stack.
const PHASES = [
    "model catalog load" => has(:load_model_catalog),
    "parse + elaborate + compile" => has(:parse_spice, :spice_circuit, :spice_compile),
    "initial operating point" => has(:solve_dc, :initialize_nonlinear, :_transient_state),
    "TD integration (incl. outputs)" => has(:_td_integrate, :_solve_linear_transient),
    "adaptive: output samples (rate solve)" => has(:_td_output_range!),
    "adaptive: dense-output projection" => has(:_td_project_dense!),
    "adaptive: device currents" => has(:_nl_device_currents!),
    "linear: output record (currents, rate, energy)" => has(:_transient_record!),
    "result vectors (copy, names, .save)" => frames -> (:_spice_tran in frames && !(:solve_transient in frames)) ||
        any(in((:_spice_vector_set, :_spice_apply_save)), frames),
]

function phase_shares(deck; seconds=3.0)
    run_netlist(deck)
    t = @elapsed run_netlist(deck)
    reps = max(1, ceil(Int, seconds / t))
    Profile.clear()
    Profile.init(n=10^7, delay=max(1e-4, min(1e-3, t / 200)))
    @profile for _ in 1:reps
        run_netlist(deck)
    end
    data = Profile.fetch(include_meta=false)
    names = Dict{UInt64,Vector{Symbol}}()
    counts = zeros(Int, length(PHASES))
    total = 0
    stack = Symbol[]
    for ip in data
        if ip == 0
            frames = Set(stack)
            empty!(stack)
            # Only samples inside run_netlist (other threads' and profiler samples excluded).
            :run_netlist in frames || continue
            total += 1
            for (k, (_, phase)) in enumerate(PHASES)
                counts[k] += phase(frames)
            end
            continue
        end
        append!(stack, get!(() -> [f.func for f in Profile.lookup(ip)], names, ip))
    end
    return t, counts ./ max(total, 1)
end

function main()
    io = IOBuffer()
    println(io, "| Deck | warm (ms) | ", join(first.(PHASES), " | "), " |")
    println(io, "|---|---:|", repeat("---:|", length(PHASES)))
    for name in NAMES
        deck = case_deck(only(select_cases([name]; large=true)))
        t, shares = phase_shares(deck)
        println(io, "| ", name, " | ", @sprintf("%.1f", 1e3t), " | ",
            join([@sprintf("%.0f %%", 100x) for x in shares], " | "), " |")
        flush(stdout)
    end
    table = String(take!(io))
    print(table)
    out = joinpath(@__DIR__, "..", "results", "parity", "profile_decks.md")
    mkpath(dirname(out))
    write(out, table)
end

main()
