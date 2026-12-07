# Parallel RLC and capacitively coupled resonators

These examples use physical R/L/C netlists and independent current sources,
not synthetic two-port coupling blocks. They need only the package's existing
dependencies; output is textual, with resolved frequency sweeps rather than
plotting dependencies.
The additional pulsed hybridization example below generates offline comparison
plots using the existing dependency-free SVG renderer.

From the package root:

```sh
julia --startup-file=no --project=. examples/experiments/parallel_rlc.jl
julia --startup-file=no --project=. examples/experiments/coupled_resonators.jl
julia --startup-file=no --project=. examples/experiments/resonator_hybridization.jl
julia --startup-file=no --project=. -e 'using CircuitDynamics, Test, LinearAlgebra; include("test/resonator_examples.jl")'
```

The scripts define separate modules and run only when executed directly, so
including them does not launch sweeps or print output. The standalone test file
can also be included in a test runner.

## Current-driven parallel RLC

The [passive netlist](../examples/netlists/parallel_rlc.cir) puts all three
elements between `tank` and ground:

```text
Rloss tank 0 100k
Lres tank 0 1u
Cres tank 0 1p
.port probe tank 0 50
```

The [driven fixture](../examples/netlists/parallel_rlc_driven.cir) adds
`Idrive 0 tank DC 1u AC 10u 0`. Positive source current flows from ground
into the tank. `Rloss` is the physical parallel loss, not series resistance
of the inductor, source resistance, or a hidden port termination.

For positive angular frequency \(\omega=2\pi f\),

\[
Y(\omega)=G+jB(\omega),\quad G=1/R,\quad
B(\omega)=\omega C-\frac{1}{\omega L},\quad
Z(\omega)=\frac{1}{Y(\omega)},\quad V=I Z.
\]

An ideal current source therefore produces a **voltage/impedance maximum**
at susceptance cancellation:

\[
f_0=\frac{1}{2\pi\sqrt{LC}},\quad |Z(f_0)|=R,\quad
Q=R\sqrt{\frac{C}{L}}=\omega_0 R C,\quad
\Delta f=\frac{1}{2\pi R C}.
\]

With \(R=100\,\mathrm{k\Omega}, L=1\,\mathrm{\mu H}, C=1\,\mathrm{pF}\):

| Quantity | Prediction |
| --- | ---: |
| Resonance | 159.154943 MHz |
| Impedance at resonance | 100,000 ohm |
| Voltage with 10 uA peak drive | 1 V peak |
| Unloaded Q | 100 |
| Half-power bandwidth | 1.591549 MHz |

“Unloaded” here means no external termination, but includes `Rloss`.
Half power means half the resistor's dissipated power, or equivalently
half \(|V|^2\) for the fixed current drive. The **exact**, not narrowband
approximated, edges satisfy \(B(\omega_\pm)=\pm G\):

\[
\omega_\pm=\frac{\sqrt{G^2+4C/L}\pm G}{2C},\qquad
\omega_+-\omega_-=\frac{G}{C},\qquad
\omega_+\omega_-=\omega_0^2.
\]

The script solves at both exact edges and sweeps 20,001 points from
\(0.9f_0\) to \(1.1f_0\) (about 1.59 kHz spacing), interpolating the
measured half-power crossings. It checks the whole response against the
independent scalar admittance inverse.

Do not use the series-RLC formula \(Q=\omega_0L/R\) for this topology.
Also, a directly connected ideal voltage source clamps tank voltage and
does not demonstrate this current-driven impedance maximum.

## Two capacitively coupled parallel tanks

The [passive coupled netlist](../examples/netlists/coupled_resonators.cir)
has identical shunt \(R,L,C\) tanks at `left` and `right`, and a single
`Ccouple left right 0.1p`. In particular, the coupling capacitor is
**between resonator nodes**, not an extra capacitance to ground.

For node voltages \(v=(v_1,v_2)^T\) and injected currents \(i\),

\[
C_m=\begin{pmatrix}C+C_c&-C_c\\-C_c&C+C_c\end{pmatrix},\qquad
Y(\omega)=G\,\mathbf 1+j\left(\omega C_m-\frac{\mathbf 1}{\omega L}\right),
\qquad v=Y^{-1}i.
\]

Here \(\mathbf 1\) denotes the identity matrix. Equal tank components and
equal losses make the real orthonormal modal vectors
\(u_s=(1,1)^T/\sqrt2\), \(u_a=(1,-1)^T/\sqrt2\) diagonalize both
capacitance and conductance. Their effective capacitances are \(C\) and
\(C+2C_c\), giving the **undamped eigenfrequencies**

\[
f_s=f_\mathrm{uncoupled}=\frac{1}{2\pi\sqrt{LC}},\qquad
f_a=\frac{1}{2\pi\sqrt{L(C+2C_c)}}.
\]

The symmetric mode has zero coupling-capacitor voltage and is unchanged.
The antisymmetric mode charges that capacitor and shifts **downward**:
approximately 145.287921 MHz for the supplied values, versus
159.154943 MHz for the symmetric mode. The split is about 13.867 MHz,
well above the intrinsic modal bandwidths (1.326291 MHz antisymmetric,
1.591549 MHz symmetric). Modal Q values are about 109.545 and 100.

The [driven fixture](../examples/netlists/coupled_resonators_driven.cir)
defines two ground-to-node current sources. A 10 uA peak left-only
drive excites both modes:

\[
Z_s=(G+j(\omega C-1/(\omega L)))^{-1},\quad
Z_a=(G+j(\omega(C+2C_c)-1/(\omega L)))^{-1},
\]
\[
v_1=\tfrac I2(Z_s+Z_a),\qquad v_2=\tfrac I2(Z_s-Z_a).
\]

The script sweeps 12,001 points over both modes (about 4.3 kHz spacing),
checks \(Y^{-1}i\), and reports two measurable local voltage peaks.
Those single-drive peaks are **not exactly the eigenfrequencies**:
finite loss and interference with the other mode shift the maxima.
It also reports peaks after adding explicit equal 100-kohm loads.
With the default grid, unloaded local peaks are 145.251084 and
159.193716 MHz; with those physical loads they are 145.156529 and
159.301166 MHz. These are sampled response maxima, not pole calculations.

`CoupledResonatorsExample.modal_drive(netlist, :symmetric)` recompiles a
copy with equal AC injections, and `:antisymmetric` with opposite
injections (equivalent to the right source's AC phase being 180 degrees).
Neither changes physical tank elements or signed DC bias. At the exact
modal frequencies, these drives isolate \(v_1=v_2=IR\) and
\(v_1=-v_2=IR\), respectively. The tests also verify isolation over
frequency sweeps, rather than only at one frequency.

For the exact decoupled limit, `without_coupling` **removes the branch**.
Do not replace it with a zero-valued capacitor; passive element values
must be positive. The two eigenfrequencies become degenerate at
\(f_\mathrm{uncoupled}\); with left-only drive, the right tank has
identically zero voltage and network cross-transmission vanishes.

## Pulsed hybridization and cross-talk in TD and FD

Run [the hybridization example](../examples/experiments/resonator_hybridization.jl) to
generate `examples/plots/resonator_hybridization.html` and three SVG figures.
An optional command-line argument selects another output directory. The HTML
page is self-contained and needs no network connection or plotting package.

It reuses the passive coupled-tank netlist above, adding zero-DC independent
current sources. AC uses a unit left current to measure the self/cross
transimpedances `Z11=Vleft/Ileft` and `Z21=Vright/Ileft`; the right injection is
zero. Transient uses a **single left-only 1-mA pulse**, delayed 20 ns, with a
1-ns plateau and 0.2-ns rise/fall ramps. The repeat period exceeds the observation
window. All initial capacitor voltages and inductor currents are zero.

The figures show:

1. **Hybridization:** varying only the right capacitance sweeps its bare
   frequency across the left one. The generalized eigenproblem
   `diag(1/L) u = omega^2 C_m u` gives two noncrossing hybridized frequencies.
   Mode character is shown as `|u_left|^2/(|u_left|^2+|u_right|^2)`, explicitly
   a voltage weight, not an energy participation ratio.
2. **FD cross-talk:** both self and cross response have the two-mode structure.
   `|Vright/Vleft|` can exceed one where the driven node has a cancellation;
   it is not a power efficiency. Absolute cross-transimpedance is plotted too.
3. **TD pulse response:** both tanks ring and beat although only the left is
   driven. Their individual LC energies and the coupling-capacitor energy are
   tracked separately. Removing the coupling makes the right response exactly
   zero in both domains.
4. **Pulse spectra and convergence:** direct Fourier integrals of TD voltages
   agree with FD predictions from the exact spectrum of the same trapezoidal
   pulse. Peak-normalized **complex** errors include phase and converge as the
   time step is refined.

For the default circuit, undamped modes are 145.287921 and 159.154943 MHz;
their splitting corresponds to a 72.114-ns beat period. The pulse produces
approximately 1.013 V peak on the left and 0.884 V on the right. These are
transient peaks, not steady-state AC phasors.

### A pulse spectrum is not an HB coefficient

The plotted spectrum is

\[
X_T(\omega)=\int_0^T x(t)e^{-j\omega t}\,dt,
\]

in V seconds for voltage, displayed as **V ns**. There is no half-peak/RMS
factor or PSD interpretation. The exact integral of a zero-baseline pulse
with equal ramps is the product of two sinc factors with its center-time phase.
TD integrals use trapezoidal quadrature of full-resolution uniform samples;
display-only downsampling never affects these metrics.

Integration by parts of the shared descriptor gives

\[
(K+j\omega E)X_T=B_T-E[x(T)e^{-j\omega T}-x(0)].
\]

The endpoint term matters when ringdown remains at the end of the observation
window. The example retains it rather than pretending a finite-window transform
is an infinite steady-state response. The exact pulse spectrum supplies `B_T`,
since the full pulse lies inside the window. A short-window regression verifies
that omitting the stored-state term causes a substantial mismatch.

With a 2-us window and 200, 400 and 800 samples per symmetric-mode period,
maximum errors normalized by each tank's FD spectral peak are approximately
**1.6333%, 0.4083% and 0.1021%**, improving by about four per step halving.
At the finest step, omitting the tail term changes the spectrum by about
0.0263%. The FD spectrum and the raw TD spectrum agree within 0.2% even without
that small long-window correction.

The example validates shared linear circuit equations. It does not add
nonlinear resonator dynamics, general multitone HB, or new measured-network
macromodels. Equal 100-kohm tank losses are physical; `.port` annotations remain
metadata, not hidden terminations.

## Ports, loading and natural poles are different things

`.port` declares reference impedance and polarity. It does **not** add a
resistor to `solve_ac`, `solve_dc`, or `solve_harmonics`. Use physical
resistors to model current-source output resistance or actual loads.
Nonzero independent sources are not permitted in `netlist_network`;
extract RF networks from the passive fixtures.

`netlist_network` uses matched wave boundary conditions. For equal real
reference impedance \(z_0\), the independent analytic check is

\[
S=(\mathbf 1-z_0Y)(\mathbf 1+z_0Y)^{-1}.
\]

Matched loading adds \(1/z_0\) to each node's conductance when solving
the wave-driven circuit; it does not redefine physical `Rloss`.
The corresponding physical current-drive circuit has
\(R_\mathrm{eff}=(1/R+1/z_0)^{-1}\). For left-only drive the relation is

\[
v_\mathrm{loaded}=\frac{I z_0}{2}(S+\mathbf 1)e_1.
\]

The coupled netlist intentionally uses 100-kohm references:
\(R_\mathrm{eff}=50\) kohm and modal Q values halve, still allowing
resolved peaks. The parallel netlist uses a conventional 50-ohm
reference to illustrate the opposite regime:
\(R_\mathrm{eff}\approx49.975\) ohm and \(Q\approx0.049975\).
Direct 50-ohm terminations heavily load these high-impedance tanks.

For an isolated mode with effective capacitance \(C_\mathrm{mode}\),
the source-free poles obey

\[
s^2+\frac{G_\mathrm{total}}{C_\mathrm{mode}}s+
\frac1{LC_\mathrm{mode}}=0.
\]

When underdamped, their oscillation frequency is
\(\sqrt{\omega_0^2-(G_\mathrm{total}/(2C_\mathrm{mode}))^2}/(2\pi)\),
not the undamped eigenfrequency. With 50-ohm loads these modes are
overdamped. An isolated current-driven \(|Z|\) maximum still occurs
at \(B=0\), even in that regime, but it is very broad; it does not imply
an oscillatory natural pole or observable two-mode splitting.

## DC, Fourier coefficients and HB limits

At physical DC, each ideal shunt inductor is an **exact short** and each
capacitor an **exact open**. Tank voltages are zero, and DC source
current flows through the corresponding inductor. In the coupled driven
fixture, `ILleft = +1 uA`, `ILright = -1 uA`, where branch current is
node-to-ground. The negative right DC source is deliberate; it tests
signed conventions, not an added RF load or a bias-dependent component.

`solve_ac` uses peak phasors. `solve_harmonics` solves the full linear
descriptor and uses

\[
v(t)=V_0+2\operatorname{Re}\sum_{k=1}^H V_k e^{jk\omega_0t}.
\]

Thus its fundamental drive and voltage coefficients are **half** their
AC peak phasors, while DC is unchanged. Default higher harmonics vanish;
complete `source_spectra` overrides can supply commensurate tones in the
same half-peak convention. This is a linear steady-state Fourier solve,
not nonlinear harmonic generation or transient time integration.

The existing `HBProblem(...; nodes=...)` eliminates auxiliary unknowns
at every harmonic, including DC. Retaining these tank voltages leaves
ideal shunt-inductor current blocks singular at DC, so that reduction
is **not valid for these fixtures**. The tests expect `CircuitSolveError`
and use `solve_harmonics` instead. No epsilon shunts, fake DC admittances,
general MNA-HB solver, or transient solver are introduced.

## Energy and independent validation

For AC peak phasors, cycle-average stored energy and physical resistor
loss in the coupled tanks are

\[
\overline W=\tfrac14\left[L(|I_{L1}|^2+|I_{L2}|^2)
 +C(|v_1|^2+|v_2|^2)+C_c|v_1-v_2|^2\right],\qquad
P_R=\frac{|v_1|^2+|v_2|^2}{2R}.
\]

Positive eigenvalues \(C,C+2C_c\) guarantee positive capacitive energy.
Tests compare injected power \(\operatorname{Re}(v^\dagger i)/2\)
with resistor loss and verify \(\omega_0\overline W/P_R=Q\) for isolated
modes. They also check branch KCL, reciprocal/passive S matrices,
independent capacitance eigenvectors, analytic admittance inverses,
measured single-drive peaks, exact-frequency modal responses, physical
loading, decoupling, exact DC shorts, and Fourier normalization.

The ideal component values illustrate the mathematics near 159 MHz;
real inductors at these frequencies need measured parasitics, self-resonance,
and frequency-dependent loss for hardware prediction.
