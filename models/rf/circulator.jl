function _catalog_circulator(p)
    P = [0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
    RealMultiport(zeros(0, 0), zeros(0, 0), zeros(0, 3), zeros(3, 0), P,
        fill(p["z0"], 3); energy=:lossless)
end

function _catalog_circulator_lowpass(p)
    P = [0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
    amplitude, pole = p["amplitude"], p["pole"]
    RealMultiport(Matrix{Float64}(I, 3, 3), -pole .* Matrix{Float64}(I, 3, 3),
        pole .* Matrix{Float64}(I, 3, 3), amplitude .* P, zeros(3, 3), fill(p["z0"], 3);
        energy=:passive, storage=(2amplitude^2/pole) .* Matrix{Float64}(I, 3, 3),
        state_units=fill(:sqrt_watt, 3))
end

# Catalog declaration (generates the TOML catalog entry; see `write_model_catalog`).
_declare_catalog!(_catalog_circulator, :main, "circulator";
    id="rf.circulator", version=1,
    description="Ideal real cyclic circulation 1->2->3->1",
    capabilities=["td", "ac", "linear_hb"],
    validity="Ideal lossless memoryless real cyclic wave matrix; no ferrite/material claim",
    energy="lossless", noise="unsupported",
    parameters=[
        (name="z0", unit="ohm", default=50.0, lower=0.0, strict_lower=true)],
    ports=[
        (name="p1", positive="p1p", negative="p1n", reference="z0"),
        (name="p2", positive="p2p", negative="p2n", reference="z0"),
        (name="p3", positive="p3p", negative="p3n", reference="z0")])

_declare_catalog!(_catalog_circulator_lowpass, :main, "circulator_lowpass";
    id="rf.circulator.lowpass", version=1,
    description="Illustrative causal lossy low-pass cyclic realization, not a fitted ferrite circulator",
    capabilities=["td", "ac", "linear_hb"],
    validity="Mathematical S(s)=amplitude*pole/(s+pole)*P, fixed references; illustrative realization only",
    energy="passive", noise="unsupported",
    parameters=[
        (name="amplitude", unit="one", default=0.8, lower=0.0, upper=1.0),
        (name="pole", unit="radian_per_second", default=6.283185307179586e6, lower=0.0, strict_lower=true),
        (name="z0", unit="ohm", default=50.0, lower=0.0, strict_lower=true)],
    ports=[
        (name="p1", positive="p1p", negative="p1n", reference="z0"),
        (name="p2", positive="p2p", negative="p2n", reference="z0"),
        (name="p3", positive="p3p", negative="p3n", reference="z0")])
