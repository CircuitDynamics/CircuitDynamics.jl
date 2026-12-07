# API overview

Every exported name, grouped by area. Each has a docstring: use `?name` in the
REPL (e.g. `?run_netlist`). Guides with worked usage are linked per section;
see the [documentation index](README.md).

## SPICE decks — [netlists](netlists.md#spice-compatible-decks-run_netlist)

| Name | Purpose |
|---|---|
| `run_netlist`, `NetlistRun`, `AnalysisResult`, `measurement` | Execute `.op/.dc/.ac/.tran/.step/.meas`; named results and vectors |
| `parse_spice`, `read_spice`, `SpiceDeck` | Read decks (`.include`, `.lib`, continuations) |
| `spice_circuit`, `SpiceCircuit`, `SpiceDevice` | Elaborate parameters, subcircuits, sources and devices |
| `spice_compile` | Linear `LinearCircuit` or `CompiledNonlinearCircuit` |
| `read_raw`, `write_raw`, `raw_steps`, `RawPlot` | LTspice/ngspice `.raw` waveform files |
| `netlist_text`, `spice_card`, `spice_number` | Export netlists as SPICE cards; SPICE number syntax |

## Linear netlists and hierarchy — [netlists](netlists.md), [meta-components](metacomponents.md)

`parse_netlist`, `read_netlist`, `Netlist`, `NetlistElement`, `NetlistPort`,
`compile_netlist`, `LinearCircuit`, `flatten_netlist`, `HierarchicalNetlist`,
`MetaComponent`, `ComponentInstance`, `ComponentLibrary`, `register_component!`,
`netlist_network` (S parameters of a netlist with `.port`s).

## Models, devices and assembly — [devices](devices.md), [nonlinear models](nonlinear-models.md), [models](models-v1.md)

- Registry and instances: `load_model_catalog`, `load_nonlinear_catalog`,
  `write_model_catalog`,
  `ModelRegistry`, `ModelDefinition`, `ModelParameter`, `ModelPort`, `SIValue`,
  `model_ids`, `register_model!`, `instantiate_model`, `ModelInstance`,
  `ModelAssembly`, `compile_models`, `compile_nonlinear`, `CompiledModelCircuit`,
  `CompiledNonlinearCircuit`.
- N-terminal devices: `@device`, `DeviceTemplate`, `TerminalDevice`,
  `device_values`, `device_storage`, `device_states`, `device_terminals`,
  `device_instance`, `register_device!`, `device_currents`, `behavioral_device`,
  `behavioral_instance`, `SpiceDiode`, `SpiceBJT`, `SpiceMOSFET`, `SpiceJFET`,
  `SmoothSwitch`.
- Branch constitutive laws: `BranchConstitutive`, `AbstractConstitutiveModel`,
  `ConstitutiveQuantity`, `constitutive_values`, `constitutive_energy`,
  `constitutive_dissipation`, `CurrentChargeLaw`, `VoltagePolynomial`,
  `compile_current_charge`, `current_charge_values`, `@poly`,
  `nonlinear_values`, `nonlinear_residual`.
- Catalog primitives: `DiodeModel`, `NonlinearCapacitor`, `JosephsonJunction`,
  `REDUCED_FLUX_QUANTUM`, `KineticInductor`, `LossyCapacitor`, `SeriesRLC`,
  `RealMultiport`.
- HB-branch devices (nodal HB): `AbstractNonlinearDevice`, `Diode`,
  `PolynomialDevice`, `device_current`, `device_conductance`, `device_charge`,
  `device_capacitance`.
- Sources: `SinusoidalSource`, `PulseSource`, `PWLSource`, `ExpSource`,
  `SFFMSource`, `source_value`, `source_breakpoints`.

## Analyses — [solvers](solvers.md)

| Analysis | Names |
|---|---|
| DC | `solve_dc` (linear, model and nonlinear methods; `homotopy`), `NonlinearOperatingPoint` |
| AC | `solve_ac`, `CircuitResult`, `ModelFrequencyResult`, `NonlinearFrequencyResult` |
| Transient | `solve_transient`, `initialize_nonlinear`, `TransientResult`, `ModelTransientResult`, `NonlinearTransientResult` |
| Harmonic balance | `solve_hb`, `solve_harmonics`, `HBProblem`, `HBBranch`, `HBWorkspace`, `HBResult`, `NonlinearHBProblem`, `NonlinearHBResult`, `MultiToneHBProblem`, `MultiToneHBResult`, `BoxTruncation`, `DiamondTruncation`, `mixing_index`, `mixing_frequencies`, `hb_waveform`, `hb_residual`, `hb_jacobian`, `hb_coefficients`, `hb_coordinates`, `hb_small_signal`, `hb_covariance` ([guide](harmonic_balance.md)) |
| Linear blocks in AC/HB/DC | `LinearBlock`, `block_admittance` |
| Sweeps | `sweep`, `SweepError` |
| Observables | `node_voltage`, `branch_current`, `device_currents`, `model_power`, `model_state`, `model_waves`, `model_scattering`, `model_noise` |
| Errors | `CircuitSolveError`, `NonlinearConvergenceError`, `HBConvergenceError`, `PassivityError`, `ReductionToleranceError`, `SectionReductionError`, `NanowireIntegrationError` |

## Numerical core — [solvers](solvers.md#linear-solves-newton-convergence-and-dc-homotopy), [performance](performance.md)

`LinearSolveCache`, `factorize!`, `solve!`, `NonlinearEvaluator`, `evaluate!`,
`jacobian_prototype`, `combine_jacobian!`, `limit_step!`, `ThreadedEvaluator`.

## Reduction — [network reduction](network-reduction.md), [reduced TD](reduced-td.md), [sections](nonlinear-section-reduction.md)

- Exact: `simplify_netlist`, `SimplificationMap`, `reconstruct`,
  `ReconstructedResult`.
- Output selection ([output selection](output-selection.md)):
  `optimize_for_selection`, `SelectionReconstruction`, `SelectedResult`.
- PRIMA/SPRIM: `reduce_linear`, `ReducedLinearCircuit`, `ReductionOptions`,
  `reduced_transfer`, `ReducedFrequencyResult`, `passivity_check`.
- TD models: `compile_td`, `compile_reduced_td`, `CompiledTDModel`, `TD`,
  `ReducedTD`, `ReducedTransientResult`, `td_transfer`.
- Ports: `reduce_ports`, `compile_network`, `CompiledPortNetwork`,
  `evaluate_network`, `port_response`.
- Nonlinear LC sections: `LCSection`, `compile_lc_section`,
  `assemble_section_chain`, `ReducedLCSection`, `SectionReductionOptions`,
  `train_reduced_section`, `validate_section_reduction`, `SectionTransientResult`.

## RF networks — [network](network.md), [vector fitting](vector-fitting.md)

- Data and conversions: `Frequency`, `Network`, `nports`, `s2z`, `z2s`, `s2y`,
  `y2s`, in-place `s2z!`, `z2s!`, `s2y!`, `y2s!` (with `ConversionWorkspace`),
  `s2t`, `t2s`,
  `renormalize`, `s_db`, `group_delay`, `interpolate`, `ispassive`,
  `isreciprocal`.
- Composition: `cascade`, `cascade!`, `connect`, `innerconnect`, `terminate`.
- Media: `matched`, `thru`, `load`, `short`, `open_circuit`,
  `transmission_line`, `series_impedance`, `shunt_admittance`, `attenuator`,
  `series_rlc`, `rlc_impedance`, `rlc_admittance`, `resonance_frequency`,
  `quality_factor`.
- Files: `read_touchstone`, `write_touchstone`.
- Rational models: `vector_fit`, `RationalModel`, `rational_response`,
  `state_space`, `passivity_violations`.

## Noise — [noise](noise.md)

`NoiseNetwork`, `AbstractNoiseModel`, `ThermalNoise`, `CallenWeltonNoise`,
`thermal_noise_psd`, `CovarianceNoise`,
`WhiteNoise`, `ShotNoise`, `FlickerNoise`, `noise_covariance`,
`propagate_covariance`, `linearized_covariance`, `output_noise_psd`,
`noise_factor`, `noise_figure`, `shot_noise_psd`, `flicker_noise_psd`,
`integrate_noise_psd`, `integrated_noise_power`.

## Superconducting nanowires — [nanowires](nanowires.md), [transient netlists](transient-netlists.md)

`Nanowire`, `SNSPD`, `NTron`, `GalvanicNTron`, `CurrentPulse`, `EnergyPulse`,
`NanowireTrace`, `simulate_snspd`, `simulate_ntron`, `critical_current`,
`nanowire_resistance`, `nanowire_impedance`, `nanowire_network`,
`pulse_energy`, `HotspotModel`, `HotspotAttachment`, `HotspotEvent`,
`hotspot_parameters`, `hotspot_rate`, `hotspot_resistance`,
`MovingBoundaryNanowire`, `MovingBoundaryState`, `moving_boundary_rate`,
`moving_boundary_derivative`, `moving_boundary_correct`,
`moving_boundary_scales`, `moving_boundary_transition`.

## Optional extensions — [optional backends](optional-linear-backends.md), [SciML nonlinear](sciml-nonlinear.md)

Available after `using Symbolics` / `using SciMLBase`: `symbolic_circuit`,
`SymbolicCircuit`, `symbolic_response`, `SymbolicResponse`,
`evaluate_symbolic`, `sciml_circuit`, `SciMLCircuit`, `SciMLNonlinearCircuit`,
`sciml_problem`, `sciml_state`, `SciMLCircuitResult`, `SciMLNonlinearResult`.

> Not yet included: `LinearStateSpaceBlock`/`state_space_instance`, event and
> delay-line APIs, and partition/latency options.
