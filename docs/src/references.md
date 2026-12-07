# References and acknowledgments

Numbers match the reference list in the repository README. Each entry says what
the source is and what exactly it contributed here. Citing a source credits the
idea; it does not mean code was copied. Where code or formulas are adapted, the
attribution and license notices are in the repository's `NOTICE` and `licenses/`
files.

!!! note "TODO: complete the bibliography"
    Entries marked **TODO** still need full bibliographic details (title, year,
    institution, DOI or URL) and a description of how they were used. They are
    listed so the intended credit is not lost; they are not final citations.

## How to cite

If you use CircuitDynamics.jl in research, please cite the software using the
metadata in [CITATION.cff](https://github.com/itstorque/CircuitDynamics.jl/blob/main/CITATION.cff)
and include the commit hash used, since the project is under active development.

> Torque El Dandachi. *CircuitDynamics.jl: A native Julia circuit and RF
> simulator* [Computer software].
> <https://github.com/itstorque/CircuitDynamics.jl>.

The [GitHub repository](https://github.com/itstorque/CircuitDynamics.jl) provides
APA and BibTeX exports through **Cite this repository**. There is no companion
paper yet; this citation refers to the software itself.

## People and groups

Parts of this work were done in Karl K. Berggren's Quantum Nanostructures and
Nanofabrication (QNN) group at MIT. Discussions with K. P. O'Brien, author of
JosephsonCircuits.jl, helped shape the harmonic-balance and Josephson work.

## Software

**[1] scikit-rf** (BSD-3-Clause). <https://github.com/scikit-rf/scikit-rf>

The RF network layer takes its conventions (S/Z/Y/T parameters, media,
Touchstone handling) from scikit-rf. A local checkout (kept under `upstream/`, excluded from the package
source) serves as the oracle for parity tests.

**[2] JosephsonCircuits.jl**, K. P. O'Brien.
<https://github.com/kpobrien/JosephsonCircuits.jl>

An inspiration for how to structure harmonic-balance analysis of superconducting
circuits in Julia, and a benchmark and cross-check for the Josephson-junction
cases (single junction DC and harmonic balance, and junction ladders), where both
packages run matched circuits and the results are compared. The underlying method
is described in [7].

**[3] snspd-spice** (qnngroup, Berggren group; MIT license).
<https://github.com/qnngroup/snspd-spice>

The reference for the superconducting-nanowire (SNSPD) models. The equations were
implemented independently in Julia. The MIT notice is retained in
`licenses/snspd-spice-MIT.txt`, and the permissions and model variants are
documented in the repository's `docs/nanowire-literature.md`.

**[16-18] SPICE-family simulators.**

- **LTspice** (Analog Devices) is the primary reference for the matched
  benchmarks (timing and waveform-error comparisons against LTspice runs) and for
  `.raw` file reading and writing. No claim of general speed superiority is made.
- **ngspice** informs deck and `.raw` conventions.
- **Xyce** (Sandia National Laboratories) is cited in the design note
  `docs/model-language-architecture.md` for its shared charge/flux (`Q`/`F`)
  device contract and its harmonic-balance loader, which informed the choice of a
  single constitutive contract for all analyses.
- No code from these tools is included.

## Superconducting nanowires (SNSPD, nTron)

**[5]** J. K. W. Yang, A. J. Kerman, E. A. Dauler, V. Anant, K. M. Rosfjord,
K. K. Berggren, "Modeling the electrical and thermal response of superconducting
nanowire single-photon detectors," *IEEE Trans. Appl. Supercond.* **17**, 581
(2007).

The electrothermal hotspot picture behind the SNSPD model.

**[6]** A. N. McCaughan and K. K. Berggren, "A superconducting-nanowire
three-terminal electrothermal device," *Nano Lett.* **14**, 5748 (2014).

The basis of the nanocryotron (nTron) device model.

**[4] T. El Dandachi, "Efficient Simulation of Large-Scale Superconducting Nanowire
Circuits," M.Eng. thesis, Dept. of EECS, Massachusetts Institute of Technology, 2023.**
<https://hdl.handle.net/1721.1/150197>. Supervisor: K. K. Berggren.

Covers a SPICE environment for nanowire devices, a procedure for checking the
stability of circuit models, and the Julia-based nanowire and nonlinear-microwave
simulator that this package grew out of.

**[13]** V. Karam, O. Medeiros, T. E. Dandachi, M. Castellani, R. Foster,
M. Colangelo, K. Berggren *et al.*, "Parameter extraction for a superconducting
thermal switch (hTron) SPICE model," *Phys. Rev. Applied* **24**, 024020 (2025).
[arXiv:2401.12360](https://arxiv.org/abs/2401.12360).

Describes the hTron (heater-nanocryotron) behavioral SPICE model and how its
parameters are extracted from measurements.

**[14] Further nanowire electro-thermal references.** **TODO.**

## Traveling-wave parametric amplifiers

**[7]** K. P. O'Brien, C. Macklin, I. Siddiqi, X. Zhang, "Resonant phase matching
of Josephson junction traveling wave parametric amplifiers," *Phys. Rev. Lett.*
**113**, 157001 (2014).

The Josephson traveling-wave amplifier modeling approach behind
JosephsonCircuits.jl and the Josephson-junction benchmark circuits.

**[8]** B. H. Eom, P. K. Day, H. G. LeDuc, J. Zmuidzinas, "A wideband, low-noise
superconducting amplifier with high dynamic range," *Nat. Phys.* **8**, 623 (2012).

The kinetic-inductance traveling-wave amplifier (KTWPA) concept behind the
kinetic-inductor model.

**[15] KTWPA simulation papers/theses.** **TODO:** the specific references.

## Microwave circuits and numerical methods

**[9]** K. Kurokawa, "Power waves and the scattering matrix," *IEEE Trans.
Microw. Theory Tech.* **13**, 194 (1965): power-wave definitions in S/Z/Y
conversion.

**[10]** R. B. Marks and D. F. Williams, "A general waveguide circuit theory,"
*J. Res. Natl. Inst. Stand. Technol.* **97**, 533 (1992): generalized
(complex-reference) S-parameter conversions.

**[11]** R. Redheffer (1959): linear fractional / star-product cascade of
two-ports. **TODO:** exact reference.

**[12]** A. Odabasioglu, M. Celik, L. T. Pileggi, "PRIMA: passive reduced-order
interconnect macromodeling algorithm," *IEEE Trans. CAD* **17**, 645 (1998): the
model-order reduction behind `reduce_linear`.

**[19]** B. Gustavsen and A. Semlyen, "Rational approximation of frequency domain
responses by vector fitting," *IEEE Trans. Power Delivery* **14**, 1052 (1999):
vector fitting of S-parameter data.

**[20]** T. A. Davis and E. Palamadai Natarajan, "Algorithm 907: KLU, a direct
sparse solver for circuit simulation problems," *ACM Trans. Math. Softw.* **37**,
36 (2010): sparse factorization (via the KLU.jl package).

**[21]** K. K. Berggren, Q.-Y. Zhao, N. Abebe, M. Chen, P. Ravindran, A. McCaughan
and J. C. Bardin, "A superconducting nanowire can be modeled by using SPICE,"
*Supercond. Sci. Technol.* **31**, 055010 (2018).
[doi:10.1088/1361-6668/aab149](https://doi.org/10.1088/1361-6668/aab149).

Two simplified one-dimensional SPICE models of a superconducting nanowire, which
underlie the nanowire device models.

**[22]** "A Multiport Approach to Thermal Noise and Scattering Parameter
Simulation of Cryogenic Experiments," arXiv:2209.04008 (2022).
[arXiv](https://arxiv.org/abs/2209.04008).

Section IV, Eq. (24) supplies the opt-in Callen-Welton symmetrized thermal
density; Sections II and V describe multiport covariance reduction and
component-specific temperatures. The implementation uses the existing native
connection solver, not code from the paper's scikit-rf prototype. The cryogenic
example is an analytic illustrative network, not the experimental fixture.
