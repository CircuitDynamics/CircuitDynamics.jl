function _catalog_resistor(p)
    MetaComponent("catalog_resistor", ["p", "n"], "R1 p n {r}"; parameters=Dict("r" => p["r"]))
end
