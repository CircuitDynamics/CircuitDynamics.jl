# Performance

This page reports measurements. For the settings and techniques that make your
own simulations faster (engines, methods, tolerances, simplification,
reduction, threads) see [Speeding up simulations](optimization.md).

All comparisons use one workload: an N-section LC low-pass ladder between 50 Ω
terminations. Each section is a 100 nH series inductor and a 40 pF shunt
capacitor, so the image impedance is 50 Ω.

![N-section LC ladder](assets/ladder.svg)

## Transient against LTspice

The ladder is driven by a 0 to 1 V pulse with 5 ns edges. Both tools run the
identical SPICE deck with `.tran 1n 5u 0 1n` (5 µs, 1 ns maximum step).

| Sections (elements) | CircuitDynamics.jl | LTspice (logged) | Speedup |
|---:|---:|---:|---:|
| 100 (200) | 0.175 s | 0.545 s | 3.1× |
| 1,000 (2,000) | 1.1 s | 6.79 s | 6.2× |
| 10,000 (20,000) | 14 s | 93.5 s | 6.7× |
| 20,000 (40,000) | 33 s | 230 s | 7.0× |
| 50,000 (100,000) | 93.1 s | 698 s | 7.5× |

![Transient computation time versus ladder size](assets/transient_sweep.png)

CircuitDynamics.jl times `run_netlist` (parse, compile, transient), warm. The
first call in a fresh process at 1,000 sections took 2.69 s including
compilation. The LTspice time is the simulator's own logged "Total elapsed time",
which excludes process start-up. The sweep used 1 to 5 runs per size (1 for
N ≥ 10,000).

## AC sweep, against scikit-rf and LTspice

S21 over 351 log-spaced points from 100 kHz to 316 MHz.

| Sections | CircuitDynamics.jl | scikit-rf | LTspice (process) | LTspice (logged) |
|---:|---:|---:|---:|---:|
| 10 | 2.19 ms | 1.03 ms | 69 ms | 2 ms |
| 100 | 5.91 ms | 6.97 ms | 82 ms | 14 ms |
| 1000 | 48.1 ms | 66.5 ms | 212 ms | 143 ms |

CircuitDynamics.jl is faster than scikit-rf at 100 and 1000 sections (1.2× and
1.4×) and about 2× slower at 10 sections, where fixed parse and compile costs
dominate. Ladder-shaped circuits (series and shunt elements along a path, with
grounded sources) are recognised when the netlist is compiled for AC and solved by a
direct O(N) elimination per frequency, the same recursion as an ABCD cascade, so
node voltages and branch currents are all still available. Circuits of any other
shape use the general sparse solver. Frequency points are solved in parallel
when Julia has more than one thread (`julia -t N`). Element currents are computed
on first access instead of for every element of every sweep. CircuitDynamics.jl agrees with
scikit-rf to 4e-11 (maximum absolute S21 difference at 1000 sections); LTspice
differs by up to 4e-2 near the cutoff, so treat its numbers as a timing reference.

Measured on an Apple M1 Max with Julia 1.11.1, Python 3.12.7 and scikit-rf 2.3.0.
These are single-machine, single-workload results. Nonlinear and harmonic-balance
performance are not covered here.

The scripts are in `benchmark/three_way/` (`bench.py` for AC, `transient.py` for
transient).
