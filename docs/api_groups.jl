const API_REFERENCE_GROUPS = (
    :spice => (
        :run_netlist, :NetlistRun, :AnalysisResult, :measurement,
        :parse_spice, :read_spice, :SpiceDeck, :spice_circuit, :SpiceCircuit,
        :SpiceDevice, :spice_compile, :read_raw, :write_raw, :raw_steps, :RawPlot,
        :netlist_text, :spice_card, :spice_number,
    ),
    :netlists => (
        :parse_netlist, :read_netlist, :Netlist, :NetlistElement, :NetlistPort,
        :compile_netlist, :LinearCircuit, :flatten_netlist, :HierarchicalNetlist,
        :MetaComponent, :ComponentInstance, :ComponentLibrary, :register_component!,
        :netlist_network,
    ),
    :models => (
        :load_model_catalog, :load_nonlinear_catalog, :write_model_catalog, :ModelRegistry, :ModelDefinition,
        :ModelParameter, :ModelPort, :SIValue, :model_ids, :register_model!,
        :instantiate_model, :ModelInstance, :ModelAssembly, :compile_models,
        :compile_nonlinear, :compile_dae, :CircuitDAE, :CompiledModelCircuit,
        :CompiledNonlinearCircuit, Symbol("@device"), :DeviceTemplate, :TerminalDevice,
        :device_values, :device_storage, :device_states, :device_terminals,
        :device_energy, :device_energy_class,
        :device_instance, :register_device!, :behavioral_device, :behavioral_instance,
        :SpiceDiode, :SpiceBJT, :SpiceMOSFET, :SpiceJFET, :SmoothSwitch,
        :HystereticSwitch, :BranchConstitutive, :AbstractConstitutiveModel,
        :ConstitutiveQuantity, :constitutive_values, :constitutive_energy,
        :constitutive_dissipation, :CurrentChargeLaw, :VoltagePolynomial,
        :compile_current_charge, :current_charge_values, Symbol("@poly"),
        :nonlinear_values, :nonlinear_residual, :DiodeModel, :NonlinearCapacitor,
        :JosephsonJunction, :REDUCED_FLUX_QUANTUM, :KineticInductor,
        :LossyCapacitor, :SeriesRLC, :RealMultiport, :AbstractNonlinearDevice,
        :Diode, :PolynomialDevice, :device_current, :device_conductance,
        :device_charge, :device_capacitance, :LinearStateSpaceBlock,
        :state_space_instance,
    ),
    :sources => (
        :SinusoidalSource, :PulseSource, :PWLSource, :ExpSource, :SFFMSource,
        :source_value, :source_breakpoints,
    ),
    :dc_ac => (
        :solve_dc, :NonlinearOperatingPoint, :solve_ac, :CircuitResult,
        :ModelFrequencyResult, :NonlinearFrequencyResult,
    ),
    :transient => (
        :solve_transient, :solve_transient_unified, :initialize_nonlinear,
        :TransientResult, :ModelTransientResult, :NonlinearTransientResult,
        :TransientEvent, :event_times, :event_count, :event_device, :event_guards!,
        :event_apply!, :event_initialize!, :event_freeze!, :event_state,
        :event_state!, :event_guard_scale, :energy_terms, :EnergyTerms,
    ),
    :hb => (
        :solve_hb, :solve_harmonics, :HBProblem, :HBBranch, :HBWorkspace, :HBResult,
        :NonlinearHBProblem, :NonlinearHBResult, :MultiToneHBProblem,
        :MultiToneHBResult, :BoxTruncation, :DiamondTruncation, :mixing_index,
        :mixing_frequencies, :hb_waveform, :hb_residual, :hb_jacobian,
        :hb_coefficients, :hb_coordinates, :hb_small_signal, :hb_covariance,
    ),
    :observables => (
        :sweep, :node_voltage, :branch_current, :device_currents, :model_power,
        :model_state, :model_waves, :model_scattering, :model_noise,
    ),
    :reduction => (
        :simplify_netlist, :SimplificationMap, :reconstruct, :ReconstructedResult,
        :reduce_linear, :ReducedLinearCircuit, :ReductionOptions, :reduced_transfer,
        :ReducedFrequencyResult, :passivity_check, :compile_td, :compile_reduced_td,
        :CompiledTDModel, :TD, :ReducedTD, :ReducedTransientResult, :td_transfer,
        :reduce_ports, :compile_network, :CompiledPortNetwork, :evaluate_network,
        :port_response, :LCSection, :compile_lc_section, :assemble_section_chain,
        :ReducedLCSection, :SectionReductionOptions, :train_reduced_section,
        :validate_section_reduction, :SectionTransientResult,
    ),
    :rf => (
        :Frequency, :Network, :nports, :s2z, :z2s, :s2y, :y2s,
        :s2z!, :z2s!, :s2y!, :y2s!, :ConversionWorkspace, :s2t, :t2s,
        :renormalize, :s_db, :group_delay, :interpolate, :ispassive, :isreciprocal,
        :cascade, :cascade!, :connect, :innerconnect, :terminate,
        :matched, :thru, :load, :short, :open_circuit, :transmission_line,
        :series_impedance, :shunt_admittance, :attenuator, :series_rlc,
        :rlc_impedance, :rlc_admittance, :resonance_frequency, :quality_factor,
        :read_touchstone, :write_touchstone, :vector_fit, :RationalModel,
        :rational_response, :state_space, :passivity_violations, :LinearBlock,
        :block_admittance, :port_block, :transmission_line_block,
    ),
    :noise => (
        :NoiseNetwork, :AbstractNoiseModel, :ThermalNoise, :CovarianceNoise,
        :WhiteNoise, :ShotNoise, :FlickerNoise, :noise_covariance,
        :propagate_covariance, :linearized_covariance, :output_noise_psd,
        :noise_factor, :noise_figure, :shot_noise_psd, :flicker_noise_psd,
        :integrate_noise_psd, :integrated_noise_power,
    ),
    :nanowires => (
        :Nanowire, :SNSPD, :NTron, :GalvanicNTron, :CurrentPulse, :EnergyPulse,
        :NanowireTrace, :simulate_snspd, :simulate_ntron, :critical_current,
        :nanowire_resistance, :nanowire_impedance, :nanowire_network, :pulse_energy,
        :HotspotModel, :HotspotAttachment, :HotspotEvent, :hotspot_parameters,
        :hotspot_rate, :hotspot_resistance, :MovingBoundaryNanowire,
        :MovingBoundaryState, :moving_boundary_rate, :moving_boundary_derivative,
        :moving_boundary_correct, :moving_boundary_scales, :moving_boundary_transition,
    ),
    :extensions => (
        :symbolic_circuit, :SymbolicCircuit, :symbolic_response, :SymbolicResponse,
        :evaluate_symbolic, :sciml_circuit, :SciMLCircuit, :SciMLNonlinearCircuit,
        :sciml_problem, :sciml_state, :SciMLCircuitResult, :SciMLNonlinearResult,
    ),
    :errors => (
        :CircuitSolveError, :NonlinearConvergenceError, :HBConvergenceError,
        :PassivityError, :ReductionToleranceError, :SectionReductionError,
        :NanowireIntegrationError, :SweepError,
    ),
)

const API_REFERENCE_LOOKUP = let lookup = IdDict{Any,Symbol}()
    exports = Set(names(CircuitDynamics))
    for (group, symbols) in API_REFERENCE_GROUPS, name in symbols
        name in exports || error("API reference group $group contains unexported name $name")
        # Optional extension exports can be undefined until the extension is loaded.
        isdefined(CircuitDynamics, name) || continue
        object = getfield(CircuitDynamics, name)
        if haskey(lookup, object) && lookup[object] != group
            error("API reference name $name belongs to both $(lookup[object]) and $group")
        end
        lookup[object] = group
    end
    lookup
end

api_reference_group(object) = get(API_REFERENCE_LOOKUP, object, :core)
