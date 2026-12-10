module CircuitDynamics

using LinearAlgebra
using SparseArrays
using Printf
using TOML
import KLU
import ForwardDiff
using StaticArrays: SVector, SMatrix, MVector, MMatrix, @SVector, @SMatrix
import FFTW
import Krylov
import QuadGK
using PrecompileTools: @setup_workload, @compile_workload

# RF network layer (lib/RFNetworks). Its public API is re-exported unchanged, and the
# functions are imported so that CircuitDynamics can add circuit-level methods.
using RFNetworks
import RFNetworks:
    AbstractNoiseModel, CallenWeltonNoise, ConversionWorkspace, CovarianceNoise,
    FlickerNoise, Frequency, Network, NoiseNetwork, RationalModel, ShotNoise,
    ThermalNoise, WhiteNoise, attenuator, cascade, cascade!, connect, flicker_noise_psd,
    group_delay, innerconnect, integrate_noise_psd, integrated_noise_power, interpolate,
    ispassive, isreciprocal, linearized_covariance, load, matched, noise_covariance,
    noise_factor, noise_figure, nports, open_circuit, output_noise_psd,
    passivity_violations, propagate_covariance, rational_response, read_touchstone,
    renormalize, s2t, s2y, s2y!, s2z, s2z!, s_db, series_impedance, short,
    shot_noise_psd, shunt_admittance, state_space, t2s, terminate, thermal_noise_psd,
    thru, transmission_line, vector_fit, write_touchstone, y2s, y2s!, z2s, z2s!
export
    AbstractNoiseModel, CallenWeltonNoise, ConversionWorkspace, CovarianceNoise,
    FlickerNoise, Frequency, Network, NoiseNetwork, RationalModel, ShotNoise,
    ThermalNoise, WhiteNoise, attenuator, cascade, cascade!, connect, flicker_noise_psd,
    group_delay, innerconnect, integrate_noise_psd, integrated_noise_power, interpolate,
    ispassive, isreciprocal, linearized_covariance, load, matched, noise_covariance,
    noise_factor, noise_figure, nports, open_circuit, output_noise_psd,
    passivity_violations, propagate_covariance, rational_response, read_touchstone,
    renormalize, s2t, s2y, s2y!, s2z, s2z!, s_db, series_impedance, short,
    shot_noise_psd, shunt_admittance, state_space, t2s, terminate, thermal_noise_psd,
    thru, transmission_line, vector_fit, write_touchstone, y2s, y2s!, z2s, z2s!
import RFNetworks: _check_real, _hb_integer, _impedances, _parameter_shape, _check_sdef,
    _vi_coeffs, _vf_realization, _state_space_block, _noise_power_references,
    _noise_covariance_array, _noise_psd_matrix, _NOISE_BOLTZMANN, _NOISE_RTOL

include("modeling/validation/scalars.jl")
include("../models/primitives/sources.jl")
include("modeling/ir/netlist.jl")
include("modeling/frontend/hierarchy.jl")
include("modeling/ports.jl")
include("modeling/definitions.jl")
include("modeling/ir/constitutive.jl")
include("modeling/frontend/equations.jl")
include("modeling/devices/terminal.jl")
include("modeling/devices/affine.jl")
include("modeling/derivatives.jl")
include("modeling/frontend/current_charge.jl")
include("modeling/frontend/polynomials.jl")
include("../models/nonlinear/legacy_devices.jl")
include("../models/nonlinear/diode.jl")
include("../models/nonlinear/charge.jl")
include("../models/nonlinear/josephson.jl")
include("../models/nonlinear/kinetic_inductor.jl")
include("../models/rf/state_space.jl")
include("modeling/instances.jl")
include("modeling/assembly.jl")
include("modeling/ir/model_circuit.jl")
include("modeling/ir/nonlinear_circuit.jl")
include("modeling/ir/optional_linear.jl")
include("modeling/validation/topology.jl")
include("modeling/validation/catalog.jl")
include("../models/primitives/resistor.jl")
include("../models/primitives/inductor.jl")
include("../models/primitives/capacitor.jl")
include("../models/primitives/lossy_capacitor.jl")
include("../models/primitives/series_rlc.jl")
include("../models/rf/attenuator.jl")
include("../models/rf/amplifier.jl")
include("../models/rf/circulator.jl")
include("../models/rf/resonators.jl")
include("../models/superconducting/compact_nanowire.jl")
include("../models/superconducting/moving_boundary.jl")
include("../models/superconducting/hotspot.jl")

include("io/catalog.jl")
include("io/netlist.jl")
include("modeling/compilation/netlist.jl")
include("modeling/compilation/hierarchy.jl")
include("modeling/compilation/models.jl")
include("modeling/compilation/nonlinear.jl")
include("modeling/derivatives/assembled.jl")
include("core/linsolve.jl")
include("core/evaluator.jl")
include("modeling/frontend/constitutive_device.jl")
include("modeling/validation/nonlinear.jl")
include("modeling/validation/optional_linear.jl")
include("modeling/frontend/optional_linear.jl")

include("analysis/ac/chain.jl")
include("analysis/ac/linear.jl")
include("analysis/ac/multiport.jl")
include("analysis/ac/models.jl")
include("analysis/dc/linear.jl")
include("analysis/dc/models.jl")
include("analysis/newton.jl")
include("analysis/dc/nonlinear.jl")
include("analysis/dc/homotopy.jl")
include("analysis/ac/nonlinear.jl")
include("analysis/transient/linear.jl")
include("analysis/transient/nanowire.jl")
include("analysis/transient/models.jl")
include("analysis/transient/integrators.jl")
include("analysis/transient/nonlinear_initialization.jl")
include("analysis/transient/nonlinear.jl")
include("analysis/harmonic_balance/nodal.jl")
include("analysis/harmonic_balance/commensurate_small_signal.jl")
include("analysis/harmonic_balance/linear.jl")
include("analysis/harmonic_balance/models.jl")
include("analysis/harmonic_balance/general_mna.jl")
include("analysis/harmonic_balance/fft.jl")
include("analysis/harmonic_balance/krylov.jl")
include("analysis/harmonic_balance/continuation.jl")
include("analysis/harmonic_balance/reduction.jl")
include("analysis/harmonic_balance/multitone.jl")
include("analysis/harmonic_balance/constitutive_lowering.jl")
include("analysis/harmonic_balance/backends.jl")
include("analysis/observables/models.jl")
include("analysis/observables/nonlinear.jl")
include("analysis/optional_linear.jl")
include("../models/rf/network_embedding.jl")
include("../models/rf/netlist_embedding.jl")
include("modeling/compilation/hb_embedding.jl")
include("reduction.jl")
include("analysis/hierarchy_adapters.jl")
include("analysis/transient/reduced.jl")
include("modeling/compilation/lc_sections.jl")
include("analysis/transient/nonlinear_sections.jl")
include("modeling/validation/analysis_contracts.jl")
include("reduction/topology.jl")
include("reduction/prima.jl")
include("rf/linear_block.jl")
include("rf/rational_models.jl")
include("analysis/sciml_nonlinear.jl")
include("io/spice/expressions.jl")
include("io/spice/waveforms.jl")
include("io/spice/deck.jl")
include("io/spice/elaborate.jl")
include("io/spice/devices.jl")
include("io/spice/run.jl")
include("io/spice/measure.jl")
include("io/spice/raw.jl")
include("io/spice/writer.jl")
include("modeling/devices/macro.jl")
include("modeling/devices/behavioral.jl")
include("modeling/devices/registry.jl")
include("../models/semiconductor/diode.jl")
include("../models/semiconductor/bjt.jl")
include("../models/semiconductor/mosfet.jl")
include("../models/semiconductor/jfet_switch.jl")
include("core/threaded_evaluator.jl")
include("analysis/sweep.jl")
include("modeling/blocks/state_space.jl")
include("analysis/unified/linear.jl")
include("analysis/transient/delays.jl")
include("analysis/transient/events.jl")
include("analysis/transient/superconducting_events.jl")
include("reduction/port_block.jl")
include("reduction/nonlinear_mor.jl")
include("reduction/selection.jl")
include("analysis/transient/energy.jl")
include("core/precompile_decks.jl")
include("core/lazy_vectors.jl")
include("core/output_selection.jl")
include("core/precompile.jl")

end
