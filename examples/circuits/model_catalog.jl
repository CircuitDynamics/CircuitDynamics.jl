module ModelCatalogCircuits

using CircuitDynamics

"""Catalog amplifier with an explicit source resistance, load and supply reservoir."""
function catalog_amplifier(; registry=load_model_catalog(), gain=3.0, pole=2pi*2e6)
    amplifier = instantiate_model(registry, "rf.amplifier.lowpass", "xamp";
        parameters=Dict("gain"=>gain, "pole"=>pole),
        ports=Dict("input"=>("input","0"), "output"=>("output","0")),
        reservoir="external_supply")
    base = parse_netlist("""
    Vdrive drive 0 DC 0 AC 2 30
    Rsource drive input 50
    Rload output 0 50
    """)
    circuit = compile_models(ModelAssembly(registry, base; instances=[amplifier]))
    return (; registry, amplifier, base, circuit)
end

end
