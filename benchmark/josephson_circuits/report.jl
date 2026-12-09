using Printf

html_escape(value) = replace(string(value), '&' => "&amp;", '<' => "&lt;",
    '>' => "&gt;", '"' => "&quot;", '\'' => "&#39;")
csv_escape(value) = "\"" * replace(string(value), "\"" => "\"\"") * "\""

const REPORT_COLUMNS = vcat(
    ["case", "analysis", "status", "validation_passed", "reference_kind", "reference_confident"],
    ["$(engine)_warm_seconds" for engine in ENGINES],
    ["speed_ratio_josephson_over_circuitdynamics",
     "speed_ratio_josephson_over_circuitdynamics_josephson",
     "speed_ratio_circuitdynamics_josephson_over_circuitdynamics"],
    ["$(engine)_$key" for key in ("preparation_seconds", "solve_seconds", "warm_min_seconds",
        "warm_max_seconds", "warm_bytes", "warm_gc_seconds", "normalized_error", "tolerance",
        "cold_wall_seconds", "cold_first_call_seconds", "cold_package_load_seconds")
        for engine in ENGINES],
)
# Engine => (label, bar colour, colour name).
const ENGINE_LABELS = Dict("circuitdynamics" => ("CircuitDynamics", "#2563eb", "blue"),
    "josephson" => ("JosephsonCircuits", "#ea580c", "orange"),
    "circuitdynamics_josephson" => ("CircuitDynamics with the JosephsonCircuits backend", "#16a34a", "green"))

function write_csv(path, rows; columns=REPORT_COLUMNS)
    open(path, "w") do io
        println(io, join(columns, ','))
        for row in rows
            println(io, join([csv_escape(get(row, key, "")) for key in columns], ','))
        end
    end
end

function timing_svg(rows)
    measured = filter(row -> get(row, "status", "") == "budget_matched", rows)
    isempty(measured) && return "<p>No verified performance ratios are available.</p>"
    width, height = 800, 70 + 95length(measured)
    limit = maximum(maximum(get(row, "$(engine)_warm_seconds", 0.0) for engine in ENGINES)
        for row in measured)
    io = IOBuffer()
    print(io, "<svg viewBox=\"0 0 $width $height\" role=\"img\" aria-label=\"Verified warm end-to-end timings\">")
    legend = join(("$(ENGINE_LABELS[string(e)][3]): $(ENGINE_LABELS[string(e)][1])" for e in ENGINES), "; ")
    print(io, "<text x=\"5\" y=\"20\">$(html_escape(legend)). Fresh preparation + solve.</text>")
    for (i, row) in enumerate(measured)
        y = 45 + 95(i - 1)
        print(io, "<text x=\"5\" y=\"$(y + 12)\">$(html_escape(row["case"]))</text>")
        for (offset, engine) in zip((0, 25, 50), string.(ENGINES))
            haskey(row, "$(engine)_warm_seconds") || continue
            color = ENGINE_LABELS[engine][2]
            seconds = row["$(engine)_warm_seconds"]
            bar = 450seconds / limit
            label = @sprintf("%.4g ms", 1000seconds)
            print(io, "<rect x=\"200\" y=\"$(y + offset)\" width=\"$bar\" height=\"18\" fill=\"$color\"/>",
                "<text x=\"$(205 + bar)\" y=\"$(y + offset + 14)\">$label</text>")
        end
    end
    print(io, "</svg>")
    return String(take!(io))
end

function write_reports(directory, rows, manifest)
    write_csv(joinpath(directory, "report.csv"), rows)
    write_toml(joinpath(directory, "manifest.toml"), manifest)
    open(joinpath(directory, "report.html"), "w") do io
        print(io, """<!doctype html><html lang="en"><meta charset="utf-8">
        <title>CircuitDynamics / JosephsonCircuits comparison</title>
        <style>body{font:15px system-ui;margin:2rem;color:#17202a}table{border-collapse:collapse}
        td,th{padding:.5rem;border:1px solid #ddd;text-align:left}svg{width:100%;max-width:1000px}
        .scroll{overflow:auto}code{background:#f4f4f4}a{color:#2563eb}</style>
        <h1>CircuitDynamics / JosephsonCircuits</h1>""")
        print(io, "<p>Mode: <b>$(html_escape(manifest["mode"]))</b>. Source revision: ",
            "<code>$(html_escape(manifest["source_revision"]))</code>.</p>")
        print(io, """<p>Ratios require both backends to meet the same physical output budget,
        pass independent physical audits, and have verified reference confidence.
        On HB cases, CircuitDynamics with its JosephsonCircuits backend is a third engine
        judged against the same references; its ratios are reported when it is also accepted.
        This is budget-matched accuracy, not a claim of identical measured errors.
        Warm timings include fresh circuit preparation and solving, not reuse of a converged pump.
        Cold wall time is a separate process containing exactly one analysis.
        Allocated bytes are allocation traffic, not peak memory.
        Validation-only runs deliberately contain no performance ratios.</p>
        <p><a href="report.csv">Full CSV</a> · <a href="manifest.toml">Provenance</a>
        · <a href="candidates.csv">All candidates and failures</a></p>""")
        print(io, timing_svg(rows), "<div class=\"scroll\"><table><thead><tr>")
        for key in REPORT_COLUMNS
            print(io, "<th>$(html_escape(key))</th>")
        end
        print(io, "</tr></thead><tbody>")
        for row in rows
            print(io, "<tr>")
            for key in REPORT_COLUMNS
                print(io, "<td>$(html_escape(get(row, key, "")))</td>")
            end
            print(io, "</tr>")
        end
        print(io, "</tbody></table></div></html>")
    end
    return directory
end
