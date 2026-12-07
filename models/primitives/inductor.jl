function _catalog_inductor(p)
    MetaComponent("catalog_inductor", ["p", "n"], "L1 p n {l}"; parameters=Dict("l" => p["l"]))
end
