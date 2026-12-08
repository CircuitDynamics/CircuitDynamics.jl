using Printf

html_escape(value) = replace(string(value), '&' => "&amp;", '<' => "&lt;",
    '>' => "&gt;", '"' => "&quot;", '\'' => "&#39;")
csv_escape(value) = "\"" * replace(string(value), "\"" => "\"\"") * "\""

const REPORT_COLUMNS = [
    "case", "analysis", "status", "validation_passed", "reference_kind", "reference_confident",
    "circuitdynamics_warm_seconds", "josephson_warm_seconds",
    "speed_ratio_josephson_over_circuitdynamics",
    "circuitdynamics_preparation_seconds", "josephson_preparation_seconds",
    "circuitdynamics_solve_seconds", "josephson_solve_seconds",
    "circuitdynamics_warm_min_seconds", "josephson_warm_min_seconds",
    "circuitdynamics_warm_max_seconds", "josephson_warm_max_seconds",
    "circuitdynamics_warm_bytes", "josephson_warm_bytes",
    "circuitdynamics_warm_gc_seconds", "josephson_warm_gc_seconds",
    "circuitdynamics_normalized_error", "josephson_normalized_error",
    "circuitdynamics_tolerance", "josephson_tolerance",
    "circuitdynamics_cold_wall_seconds", "josephson_cold_wall_seconds",
]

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
    width, height = 800, 70 + 70length(measured)
    limit = maximum(max(row["circuitdynamics_warm_seconds"], row["josephson_warm_seconds"]) for row in measured)
    io = IOBuffer()
    print(io, "<svg viewBox=\"0 0 $width $height\" role=\"img\" aria-label=\"Verified warm end-to-end timings\">")
    print(io, "<text x=\"200\" y=\"20\">Blue: CircuitDynamics; orange: JosephsonCircuits. Fresh preparation + solve.</text>")
    for (i, row) in enumerate(measured)
        y = 45 + 70(i - 1)
        print(io, "<text x=\"5\" y=\"$(y + 12)\">$(html_escape(row["case"]))</text>")
        for (offset, backend, color) in ((0, "circuitdynamics", "#2563eb"), (25, "josephson", "#ea580c"))
            seconds = row["$(backend)_warm_seconds"]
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
