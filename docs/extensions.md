# Simulation extension contracts

## Netlist-based linear embeddings

[Linear netlist compilation](netlists.md) now provides shared sparse MNA
descriptor stamps for R/L/C, controlled sources (E/G/F/H), coupled inductors (K)
and independent sources. `netlist_network` extracts a passive
RF network under declared port references; `HBProblem(f0,H,circuit; nodes=...)`
reduces both source and admittance into retained voltage nodes for the existing
nonlinear solver. The full `solve_harmonics` avoids this nodal reduction for
linear circuits with ideal branch constraints.

The descriptor `E*dx/dt+K*x=source(t)` is integrated by `solve_transient`.
For this nodal `HBProblem` frontend nonlinear devices are programmatic
`HBBranch`es; SPICE device cards (D/Q/M/J/S/W/B) compile to
`CompiledNonlinearCircuit`s and use the general `NonlinearHBProblem`
([harmonic balance](harmonic_balance.md#general-mna-harmonic-balance-nonlinearhbproblem)).

## Linear RF embeddings in harmonic balance

`HBProblem(f0, harmonics, linear::Network, source; devices=HBBranch[])`
resamples the linear network at `0, f0, ..., harmonics*f0`, converts S to port
admittance and uses its ports as HB nodes. Port currents enter the linear network.
The grid must cover **DC and every retained harmonic**. No extrapolation, guessed
DC behavior or causal rational fitting is performed. A measured file that begins
above DC needs an explicit circuit/model extension before this constructor can
be used: for compiled MNA circuits, fit it with `vector_fit` and embed the
causal `RationalModel` as a `LinearBlock` (or give `LinearBlock(...; dc=...)`);
see [vector fitting](vector-fitting.md).

S interpolation is Cartesian and the conversion uses the network's reference
impedances and wave definition. Singular port admittances are rejected. Ideal
shorts and ideal voltage constraints need a different nodal formulation; they
cannot be smuggled into this constructor as finite admittances.

## Custom noise and nonlinear devices

For a new stationary RF noise model, subtype `AbstractNoiseModel` and define
`CircuitDynamics.noise_covariance(model, network)`. Return a Hermitian PSD
port-by-port-by-frequency matrix of outgoing power-wave covariance in W/Hz.
`NoiseNetwork` validates the model's output; arbitrary port correlations are
retained. See [noise examples and details](noise.md).

For a nonlinear device, subtype `AbstractNonlinearDevice` and implement its
`current` and `conductance` methods. Devices with stored charge also implement
`charge` and `capacitance`. `HBBranch(device, positive, negative=0)` stamps its
two terminals, with node 0 as ground. The analytical conductance/capacitance
must be derivatives of the current/charge used by the residual. See
[device examples](harmonic_balance.md).

## Noise around a periodic HB solution

The HB Jacobian is real and uses this ordering for both residual current and
voltage perturbations:

```text
[DC(all nodes); Re(V1)(all nodes); Im(V1)(all nodes); ...]
```

The linearized equation is `J * delta_voltage = delta_source_current`.
`hb_covariance(result, Ccurrent)` and
`linearized_covariance(hb_jacobian(result), Ccurrent)` therefore both evaluate
`J^-1 * Ccurrent * J^-T`. The full covariance retains harmonic correlations.
The return units are V^2/Hz **if and only if** the supplied forcing covariance
is A^2/Hz in those exact coordinates.

This bridge does **not** automatically generate periodic device noise,
convert a power-wave PSD into nodal-current forcing, or assign peak/RMS and
sideband normalization. The application must provide those physical mappings.
The [integrated example](../examples/experiments/hb_noise.jl) supplies an explicit current
quadrature covariance and checks that both propagation APIs agree.

For a proper complex covariance `Cb = E[b*b']`, real packed quadrature covariance
is `0.5 * [real(Cb) -imag(Cb); imag(Cb) real(Cb)]`. Permute it into HB order and
supply the appropriate wave-to-current transfer before using the HB Jacobian.
DC is a real coordinate and has no imaginary partner. Improper complex noise
requires pseudo-covariance as well, which this convenience mapping does not model.

`propagate_covariance(H, Cvoltage)` can subsequently transform nodal fluctuations
into measurement coordinates. W/Hz applies only when the output transfer is
power-normalized; a voltage covariance is not a wave-power covariance.

All covariance validity tolerances are scale-aware. Do not compare physical
~1e-21 noise densities with a unit-sized absolute tolerance: normalize first or
use an appropriately scaled comparison.
