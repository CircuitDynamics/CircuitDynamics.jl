# Vector fitting (`vector_fit`, `RationalModel`)

`vector_fit` turns tabulated N-port data into a causal, stable pole-residue
model that can be evaluated exactly at any frequency (including DC), realized
as a real state space, and embedded in nonlinear HB/AC as a `LinearBlock`.

```julia
net = read_touchstone("filter.s2p")
model = vector_fit(net; poles=8)              # S-parameters, passivity enforced
model.rms_error, model.passive, model.perturbation
model(1.2e9)                                  # p × p response at 1.2 GHz
ss = state_space(model)                       # (; A, B, C, D) real
mp = RealMultiport(model)                     # power-wave multiport (E = I)
blk = LinearBlock(model, ["a", "out"])        # exact Y(f) in HB / AC / DC
ymodel = vector_fit(net; poles=8, parameter=:y)
vector_fit(Frequency(f), data; parameter=:y)  # raw p × p × nf data
passivity_violations(model)                   # (; crossings, worst, frequencies)
```

## Model

`H(s) = Σₖ Rₖ/(s − pₖ) + conj(Rₖ)/(s − conj pₖ) + Σ real-pole terms + D + s·E`,
`s = 2πif`. `poles` lists real poles and one upper-half-plane representative per
conjugate pair (rad/s, all with negative real part), `residues[:, :, k]` the
`p × p` residues. `:s` models keep the network's real, frequency-independent
references `z0` and `s_def`. `state_space` returns the Gilbert realization
(`p` states per real pole, `2p` per pair: `A` block `[σ ω; −ω σ] ⊗ I`, `B`
block `[2I; 0]`, `C` block `[Re R  Im R]`); a nonzero `E` has no proper
realization and is rejected.

## Algorithm

* Common poles for all `p²` responses; initial complex pairs `−β/100 ± iβ`
  spaced linearly (or logarithmically for wide bands) over the data band, plus a
  real pole for odd counts. Frequencies are normalized by the largest sample.
* `iterations` (default 10) relaxed pole relocations (Gustavsen 2006): the
  weighting function `σ(s) = d̃ + Σ c̃ φ(s)` with the relaxation
  `Re Σₖ σ(sₖ) = K`, solved by the fast per-response QR reduction; new poles
  are the zeros of `σ`, `eig(A − b c̃ᵀ/d̃)`. A vanishing `d̃` is re-solved
  with `d̃` fixed. Unstable poles are reflected into the left half plane.
* A final linear least-squares solve (column-normalized QR) gives residues,
  `D` (`asymptote=:D`, default) and optionally `E` (`:DE`) or neither (`:none`).

## Passivity

`passivity=true` (default) requires `asymptote` `:none`/`:D`. Scattering models
need power waves with constant real references (`renormalize` otherwise) and
must satisfy `σmax(S(iω)) ≤ 1`; admittance models `λmin(Y + Yᴴ) ≥ 0`.

1. Check: candidate crossing frequencies are the (near-)imaginary eigenvalues
   of the Hamiltonian matrix (scattering: `R = DᵀD − I`, immittance:
   `Q = D + Dᵀ`); the passivity measure is sampled on every band between them
   plus dense linear and logarithmic grids up to 1000× the data band. When the
   Hamiltonian is unavailable (`σmax(D) ≈ 1`, singular `Q`) sampling decides.
   A passive fit is returned unchanged.
2. Enforcement: an asymptotic violation scales `D` (shifts `D + Dᵀ`); then
   local violation maxima give linearized constraints
   `σ + Re(uᴴ ΔC (iωI − A)⁻¹B v) ≤ 1 − margin` (resp. eigenvalue constraints),
   solved for the least change of the residue matrix `C` weighted by the
   response change on the fitted samples. Iterate until the check passes
   (`passivity_iterations=50`, `passivity_margin=1e-6`, relative to the data
   magnitude for `:y`); failure raises `ArgumentError`. The relative response
   change is reported as `model.perturbation`.

## Accuracy (tests in `test/analysis/vector_fitting.jl`)

* Known 2-port admittance (one real pole, two complex pairs, 201 samples
  0–10 GHz): poles, residues and `D` recovered to ≤1e-9 relative, RMS error
  ~1e-16; extra poles still fit to ≤1e-10.
* Touchstone fixture `test/fixtures/lowpass_filter.s2p` (lossy 5th-order L-C
  low-pass, 8 significant digits): RMS error 3e-9 without passivity
  enforcement; the enforced model (the data touch `σ = 1` at DC and infinity)
  has RMS error 7e-7, perturbation 1e-6, and `σmax ≤ 1` on 0–20 GHz plus a
  logarithmic grid to 10 THz.
* The same data scaled by 1.03 (non-passive by 3 %): the enforced model is
  passive (`σmax ≤ 1 + 1e-9` on the dense grids), RMS error 0.022 to the
  non-passive data, perturbation 0.031.

> Not yet included: time-domain realization of fitted blocks inside
> nonlinear TD (`LinearStateSpaceBlock`). `RealMultiport(model)` and
> `state_space(model)` already give the causal state-space form.

A worked example fits the Touchstone fixture and checks a hold-out set:
[examples/vector_fit_touchstone.jl](../examples/vector_fit_touchstone.jl); the
fitted model drives a diode mixer in multi-tone HB in
[examples/diode_mixer_hb.jl](../examples/diode_mixer_hb.jl).
