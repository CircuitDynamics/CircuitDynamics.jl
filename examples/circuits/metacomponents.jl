module MetaComponentCircuits

using CircuitDynamics

function rc_pair()
    cell = MetaComponent("rc_cell", ["in", "out", "ref"],
        "Rseries in out {R}\nCshunt out ref {C}";
        parameters=Dict("R"=>1000, "C"=>1e-6), symbol="rc_cell")
    slow = MetaComponent("slow_cell", ["in", "out", "ref"],
        "Xcore in out ref rc_cell R={R} C={C}";
        parameters=Dict("R"=>3000, "C"=>1e-6))
    pulse = PulseSource(0, 1, 1e-3, 1e-4, 1e-4, 1e-3, 1)
    hierarchy = HierarchicalNetlist([
        NetlistElement("Vdrive", :V, "drive", "0"; ac=1, waveform=pulse),
        ComponentInstance("Xfast", cell, Dict("in"=>"drive", "out"=>"fast", "ref"=>"0")),
        ComponentInstance("Xslow", slow, ["drive", "slow", "0"])
    ]; components=ComponentLibrary([cell, slow]), title="Reusable RC cells")
    direct = Netlist([
        NetlistElement("Vdrive", :V, "drive", "0"; ac=1, waveform=pulse),
        NetlistElement("Rfast", :R, "drive", "fast"; value=1000),
        NetlistElement("Cfast", :C, "fast", "0"; value=1e-6),
        NetlistElement("Rslow", :R, "drive", "slow"; value=3000),
        NetlistElement("Cslow", :C, "slow", "0"; value=1e-6)
    ])
    return (; hierarchy, direct, pulse)
end

function resonator_pair()
    tank = MetaComponent("tank", ["signal", "ref"],
        "Rloss signal ref {R}\nLstore signal ref {L}\nCstore signal ref {C}";
        parameters=Dict("R"=>1e5, "L"=>1e-6, "C"=>1e-12), symbol="tank")
    readout = MetaComponent("readout", ["signal", "ref"],
        "Xcore signal ref tank R={R} L={L} C={C}";
        parameters=Dict("R"=>1e5, "L"=>1e-6, "C"=>1e-12))
    pulse = PulseSource(0, 1e-3, 20e-9, 0.2e-9, 0.2e-9, 1e-9, 1)
    hierarchy = HierarchicalNetlist([
        ComponentInstance("Xleft", tank, ["left", "0"]),
        ComponentInstance("Xright", readout, ["right", "0"]),
        NetlistElement("Ccouple", :C, "left", "right"; value=0.1e-12),
        NetlistElement("Idrive", :I, "0", "left"; ac=1, waveform=pulse)
    ]; components=ComponentLibrary([tank, readout]), title="Reusable coupled resonators")
    direct = Netlist([
        NetlistElement("Rleft", :R, "left", "0"; value=1e5),
        NetlistElement("Lleft", :L, "left", "0"; value=1e-6),
        NetlistElement("Cleft", :C, "left", "0"; value=1e-12),
        NetlistElement("Rright", :R, "right", "0"; value=1e5),
        NetlistElement("Lright", :L, "right", "0"; value=1e-6),
        NetlistElement("Cright", :C, "right", "0"; value=1e-12),
        NetlistElement("Ccouple", :C, "left", "right"; value=0.1e-12),
        NetlistElement("Idrive", :I, "0", "left"; ac=1, waveform=pulse)
    ])
    return (; hierarchy, direct, pulse)
end

end
