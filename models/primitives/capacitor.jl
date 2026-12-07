function _catalog_capacitor(p)
    MetaComponent("catalog_capacitor", ["p", "n"], "C1 p n {c}"; parameters=Dict("c" => p["c"]))
end
