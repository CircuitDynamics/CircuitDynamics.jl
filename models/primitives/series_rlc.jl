export SeriesRLC

"""Series RLC branch, with resistance in ohms, inductance in H and capacitance in F."""
struct SeriesRLC
    resistance::Float64
    inductance::Float64
    capacitance::Float64
    function SeriesRLC(resistance::Real, inductance::Real, capacitance::Real)
        r, l, c = Float64(resistance), Float64(inductance), Float64(capacitance)
        isfinite(r) && r >= 0 || throw(ArgumentError("resistance must be finite and nonnegative"))
        isfinite(l) && l > 0 || throw(ArgumentError("inductance must be finite and positive"))
        isfinite(c) && c > 0 || throw(ArgumentError("capacitance must be finite and positive"))
        new(r, l, c)
    end
end

function _catalog_series_rlc(p)
    MetaComponent("catalog_series_rlc", ["p", "n"], """
    XR p r catalog_resistor r={r}
    XL r c catalog_inductor l={l}
    XC c n catalog_capacitor c={c}
    """; parameters=Dict("r" => p["r"], "l" => p["l"], "c" => p["c"]))
end
