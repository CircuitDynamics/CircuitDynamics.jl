# LC ladder versus the continuous telegrapher equations

Run the independent transmission-line matching example:

```sh
julia --project=. examples/telegraph_ladder.jl
```

It generates a **100-section LC netlist**, simulates it through the existing
compiler/transient/AC APIs, and compares it with an exact continuum solution.
Both responses are explicitly labeled in the offline dashboard:

- `examples/plots/telegraph_ladder_comparison.html`
- `examples/plots/telegraph_ladder_responses.svg`
- `examples/plots/telegraph_ladder_validation.svg`
- `examples/plots/telegraph_ladder_periodic.svg`
- `examples/plots/telegraph_ladder_100.cir`

## Identical physical model and boundaries

The line is lossless: distributed series resistance and shunt conductance are
zero. Its parameters are length 2 m, inductance per length 250 nH/m and
capacitance per length 100 pF/m. Thus:

$$
Z_0=\sqrt{L'/C'}=50\ \Omega,\qquad
v=\frac{1}{\sqrt{L'C'}}=2\times10^8\ \mathrm{m/s},\qquad
\tau=\ell/v=10\ \mathrm{ns}.
$$

Both models include a 25-ohm Thevenin source resistance and a 100-ohm load.
These intentionally differ from the line impedance, so the plots show returning
waves and repeated echoes rather than only a delayed pulse. There are no hidden
RF-port terminations.

The initially unenergized line receives a 1-V source pulse starting at 2 ns,
with duration 8 ns:

$$
V_s(t)=\sin^2\left(\frac{\pi(t-t_d)}{w}\right)
\quad\text{for }t_d<t<t_d+w,
$$

and zero otherwise. Smooth edges avoid making a finite ladder reproduce an
ideal discontinuous wavefront.

## Netlist discretization

Each of the $N=100$ symmetric pi cells has series
$L_\mathrm{cell}=L'\ell/N=5$ nH and total shunt
$C_\mathrm{cell}=C'\ell/N=2$ pF. Combining adjacent half-capacitors leaves
**100 inductors and 101 capacitors**, with 1 pF at each physical endpoint and
2 pF at each interior node. This preserves both total line inductance and
capacitance, including the boundaries.

The generated netlist has a unit AC source and zero DC source. Its transient
pulse is passed explicitly via `waveforms=Dict("vdrive"=>pulse)` in the
[example](../examples/telegraph_ladder.jl), with source endpoints scheduled as
breakpoints. An AC card is not interpreted as a transient waveform.

## Independent continuum PDE solution

For this lossless case, the actual telegrapher equations are:

$$
\frac{\partial V}{\partial x}=-L'\frac{\partial I}{\partial t},
\qquad
\frac{\partial I}{\partial x}=-C'\frac{\partial V}{\partial t}.
$$

The example solves them analytically by characteristics:

$$
V(x,t)=A(t-x/v)+\Gamma_L A(t-(2\ell-x)/v),
$$

$$
I(x,t)=\frac{A(t-x/v)-\Gamma_L A(t-(2\ell-x)/v)}{Z_0}.
$$

Applying $V(0,t)+R_s I(0,t)=V_s(t)$ and
$V(\ell,t)=R_L I(\ell,t)$ gives:

$$
\Gamma_s=\frac{R_s-Z_0}{R_s+Z_0},\quad
\Gamma_L=\frac{R_L-Z_0}{R_L+Z_0},\quad
A(t)=\frac{Z_0}{R_s+Z_0}
\sum_{m=0}^{\infty}(\Gamma_s\Gamma_L)^m V_s(t-2m\tau).
$$

Causality makes this sum finite at every observed time. **No ladder state,
FFT of the ladder response, or second numerical spatial grid enters the PDE
reference.** Tests independently check both boundary conditions, finite-
difference PDE residuals, matched-line behavior and the continuum ABCD transfer.

Here $\Gamma_s\Gamma_L=-1/9$, so successive load echoes, spaced 20 ns apart,
alternate in sign. Their exact peak voltages are $8/9$, $-8/81$ and $8/729$ V.

## Plots and accuracy

The first figure overlays the input, midpoint and load transient responses,
then amplifies the signed differences in millivolts. The second compares
the independently computed AC transfer, phase discrepancy and spatial
refinement.

For AC, the exact load transfer is:

$$
H(f)=\frac{\dfrac{Z_0}{R_s+Z_0}(1+\Gamma_L)e^{-j2\pi f\tau}}
{1-\Gamma_s\Gamma_L e^{-j4\pi f\tau}}.
$$

The default output spacing is approximately 14.552 ps. A second run at half
the integration step, with identical saved times, measures time-step
sensitivity. Spatial comparisons use 25, 50 and 100 cells, all at the finer
step, measuring input/load boundary errors. Their $N^{-2}$ guide is a reference,
not a fitted or guaranteed convergence rate for the finite-duration pulse.
The script temporarily uses one BLAS thread and restores the previous setting.

Transient errors divide the maximum absolute voltage difference by a single
continuum voltage peak across the three positions and observation interval.
The default example asserts **less than 1%** pulse mismatch and a time-step
change smaller than 10% of the finer-run mismatch. Frequency errors are complex
differences divided by the local exact transfer magnitude; they include phase.
The inverse pulse width marks a useful frequency scale, not a strict band limit.

Finite LC sections introduce dispersion and a finite cutoff; they are not
exactly equivalent to the continuous line. The comparison makes these
differences visible rather than tuning the PDE solution to match the netlist.
Lossy $R'L'G'C'$ lines and arbitrary frequency-dependent material laws are
outside this particular LC matching example.

## FD, HB and settled TD under periodic excitation

An isolated transient pulse cannot be directly equated with a periodic HB
solution. A **separate periodic test** repeats the same source pulse every 40 ns
and compares four consistently normalized results:

1. The exact steady-periodic PDE solution, evaluated by characteristics including
   echoes from the infinite past. A geometric bound keeps the omitted voltage
   tail below $10^{-13}$ V.
2. Linear FD harmonic solves of the 100-section netlist.
3. The actual HB solver's linear limit, with the same netlist and source spectrum.
4. The final period of a six-period transient from zero energy. The last two
   periods are compared at identical phases to independently check settlement.

FD and HB retain **64 positive harmonics plus DC** at $f_0=25$ MHz. Positive
Fourier coefficients are not peak AC phasors:

$$
V(t)=V_0+2\operatorname{Re}\sum_{k=1}^{64}V_k e^{j2\pi k f_0 t}.
$$

The source coefficients come from an exact integral of the raised-cosine pulse:

$$
c_k=\frac{V_\mathrm{pk}w}{T}e^{-j2\pi k(t_d+w/2)/T}
\left[\frac12\operatorname{sinc}(kw/T)
+\frac14\operatorname{sinc}(kw/T-1)
+\frac14\operatorname{sinc}(kw/T+1)\right],
$$

where $\operatorname{sinc}(u)=\sin(\pi u)/(\pi u)$. Each continuum voltage
coefficient is $H(kf_0)c_k$. The plotted **exact PDE waveform is not truncated
to those 64 harmonics**; a separate truncated-PDE curve isolates Fourier
truncation error from finite-section dispersion.

There are no nonlinear devices in this LC test, so FD/HB equality tests the
linear HB implementation, not nonlinear harmonic generation or convergence.
Tests also independently integrate the source coefficients and verify
improvement when the PDE reconstruction uses 32, 64 and 128 harmonics.

### Default-run matching results

| Comparison | Peak-normalized voltage error |
|---|---:|
| Single-pulse TD versus exact PDE, worst of input/midpoint/load | 0.4031% |
| Single-pulse TD change when halving the time step | 0.0121% |
| Periodic HB versus exact periodic PDE | 0.4036% |
| Settled periodic TD versus exact periodic PDE | 0.4119% |
| Exact PDE's own 64-harmonic reconstruction versus full characteristic solution | 0.0367% |

The HB and FD harmonic waveforms differ by about $1.2\times10^{-15}$ V.
The last two transient periods differ by about $4.14\times10^{-5}$ percent,
well below the finite-ladder discrepancy. The complex AC transfer error is
0.2461% up to the inverse pulse width (125 MHz), rising to 6.8729% across the
full plotted sweep through 400 MHz. This frequency dependence is why the
finite-section approximation should not be described as exact.
