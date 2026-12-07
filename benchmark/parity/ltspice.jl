# LTspice batch runs (`LTspice -b deck.cir`): wall time, the log's own
# "Total elapsed time", solver counters. Waveforms are read by the caller with
# CircuitDynamics's `read_raw`.
module ParityLTspice

export LTSPICE, run_ltspice, decode_log, parse_ltspice_log, run_with_timeout

const LTSPICE = get(ENV, "LTSPICE", "/Applications/LTspice.app/Contents/MacOS/LTspice")

"""LTspice logs are UTF-16LE (with or without BOM) or UTF-8."""
function decode_log(bytes::Vector{UInt8})
    isempty(bytes) && return ""
    if length(bytes) >= 2 && (bytes[1:2] == [0xff, 0xfe] || (bytes[2] == 0x00 && bytes[1] != 0x00))
        start = bytes[1:2] == [0xff, 0xfe] ? 3 : 1
        n = (length(bytes) - start + 1) ÷ 2
        return transcode(String, [UInt16(bytes[start+2k]) | UInt16(bytes[start+2k+1]) << 8 for k in 0:n-1])
    end
    return String(copy(bytes))
end

const FAILURE = r"(?im)^.*(?:fatal error|\berror:|syntax error|unknown parameter|unknown device|timestep too small|singular matrix|simulation failed|error on line|cannot find|could not open).*$"

"""Log time (s), counters and failure text of an LTspice log."""
function parse_ltspice_log(text::AbstractString)
    failure = match(FAILURE, text)
    m = match(r"Total elapsed time:\s*([\d.eE+-]+)\s*(milliseconds|microseconds|seconds|ms|us|s)\b"i, text)
    seconds = if m === nothing
        NaN
    else
        unit = lowercase(m[2])
        parse(Float64, m[1]) * (unit in ("milliseconds", "ms") ? 1e-3 : unit in ("microseconds", "us") ? 1e-6 : 1.0)
    end
    counters = Dict{String,Int}()
    for c in eachmatch(r"(?m)^(tranpoints|accept|rejected|totiter|traniter|matrix size|fillins)\s*=\s*(\d+)", text)
        counters[c[1]] = parse(Int, c[2])
    end
    method = match(r"(?m)^method\s*=\s*(.+)$", text)
    return (; seconds, counters, method=method === nothing ? "" : strip(method[1]),
        failure=failure === nothing ? "" : strip(failure.match))
end

"""Run `cmd` with a wall-clock limit; returns `(status, wall_seconds)` with status `:ok`, `:failed` or `:timeout`."""
function run_with_timeout(cmd::Cmd, timeout::Real; stdout=devnull, stderr=devnull)
    t0 = time()
    process = run(pipeline(cmd; stdout, stderr); wait=false)
    finished = timedwait(() -> process_exited(process), Float64(timeout); pollint=0.005)
    if finished === :timed_out
        kill(process)
        sleep(0.2)
        process_exited(process) || kill(process, Base.SIGKILL)
        return :timeout, time() - t0
    end
    wall = time() - t0
    return success(process) ? :ok : :failed, wall
end

"""
Run LTspice in batch mode on `deck` (a path). Removes stale outputs first.
Returns `(; status, wall, seconds, counters, method, failure, raw, log)`;
`status` is `:ok`, `:failed`, `:timeout` or `:missing` (no executable).
"""
function run_ltspice(deck::AbstractString; timeout::Real=600)
    base = splitext(deck)[1]
    raw, log = base * ".raw", base * ".log"
    for suffix in (".raw", ".log", ".op.raw")
        rm(base * suffix; force=true)
    end
    isfile(LTSPICE) || return (; status=:missing, wall=NaN, seconds=NaN, counters=Dict{String,Int}(), method="",
        failure="LTspice executable not found at $(LTSPICE)", raw, log)
    status, wall = run_with_timeout(`$(LTSPICE) -b $(deck)`, timeout)
    text = isfile(log) ? decode_log(read(log)) : ""
    info = parse_ltspice_log(text)
    if status == :ok && (!isempty(info.failure) || isnan(info.seconds) || !isfile(raw))
        status = :failed
    end
    failure = status == :timeout ? "timeout after $(timeout) s" :
              status == :failed ? (isempty(info.failure) ? "no completed-simulation marker or raw file" : info.failure) : ""
    return (; status, wall, info.seconds, info.counters, info.method, failure, raw, log)
end

end # module
