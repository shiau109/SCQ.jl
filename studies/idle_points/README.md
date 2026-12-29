# idle_points

Where the qubits and couplers of a chip should idle. For every set of candidate frequencies: how much the drives of the other
qubits, the ZZ and the flux noise add to the error of one layer of single-qubit pulses, and whether each planned CZ is within
reach. It says why a set is bad, and gives the standing volts of the good ones.

```powershell
julia -t auto studies/idle_points/run.jl    <case-dir>    # 3000 sets of four qubits and three couplers: 25 s with 3 threads
julia         studies/idle_points/export.jl <case-dir>
```

Use it when every qubit's f01 at its apex and its anharmonicity are measured, before the gates are tuned: every later
calibration belongs to the idle it was made at. It is a sieve. It compares sets from few numbers; measure the best two or three.

## What it computes

1. **Drives** (`drive.jl`). A qubit plays its own pulse while another one's pulse reaches it at `crosstalk` times its strength.
   All levels of the qubit, in time, without approximation in either strength, averaged over the pulses and phases of a random
   circuit. So a neighbour's 0-1 line, its 1-2 line and the two-photon line to 2 are all in it. The qubit's own pulse matters:
   a neighbour 48 MHz away does about three times as much to a qubit that is being driven at 32 ns as to one at rest.
2. **ZZ** of each `[[pair]]`, with its coupler, at the coupler bias of `biases` where it is least: 0.15 (2 pi zz `zz_time`)^2.
3. **Flux noise**, slow: a frequency spread of `flux_noise` times the slope of the arch, as a phase over one pulse.
4. **CZs.** Where the moving member stands while |11> meets the state with two excitations, and how far down that is. A set is
   dropped when a CZ is out of reach, stands in a range of `[avoid]`, or nearer than `clear` to a line of a third qubit.
5. **Every set** up to two million; more are searched from 400 starting sets, one qubit at a time. The best that differ by more
   than `apart` are listed, their ZZ computed again with the pair moved exactly onto its frequencies.

`now` is the set of `[at]`, with the couplers where they stand. A set of one layer: every qubit plays one pulse.

## Task

`example/task.toml` shows every section; `[avoid]`, `[layer]`, `[[pair]]`, `[[gate]]` and `[report]` are optional. `[model]` holds the
qubits alone, each modelled by itself, and `[anchor]` moves each onto its measured f01; a pair is modelled together only for
its ZZ.

- **`[crosstalk]`**: a ratio of Rabi rates. From a canceller of amplitude r on the target's line it is
  r x pi amplitude of the source / pi amplitude of the target. `default` is for every pair not given; there is no silent 0.
- **`flux_noise`**: `1 / (sqrt(2) pi T2* slope)` from a T2* off the apex, the slope being in the results. 2X2Q q3 and CrossV1 q4 gave
  1.15e-4 and 1.0e-4 Phi0. Without it leaving an apex costs nothing, and the study says so.
- **`[avoid]`**: what no model knows. A dip of T1, a frequency that jumps.

## Output

`output/results.h5`: `f01`, `alpha`, `slope`, `error` (qubit x set), `total`, `usable`, `cause` and `cause_error` (largest first),
`lines` and `bias` (V), `zz` and `coupler_bias` (pair x set), `gate_f01`, `gate_way`, `gate_note` (gate x set), and for every qubit
that may move `held_<q>_f01` and `held_<q>_total`: the best total with it held there.

## What is left out

- T1 and T2 themselves, and everything in `[avoid]`'s place: defects are measured, not predicted;
- several neighbours at once beyond their sum, and what a mode of the couplers does to a drive;
- crosstalk that adds up over many pulses (random strings of up to 16 pulses showed none);
- the CZ itself: `cz_gate` says where it sits and `[lines]` there what the flux lines do to it.

## Checked against

CrossV1 cd1, December 2026. Frequencies and pulses as measured; crosstalk from cancellers and a rotation map; compared with
randomized benchmarking (error per Clifford with all five driven, less each alone). No number was adjusted to it; one effect, the
qubit's own pulse, was added after a first comparison came out two to four times too low:

| | study | measured |
|---|---|---|
| q2, q5 at 32 ns (48 MHz apart) | 0.21, 0.22 % | 0.18 to 0.28, 0.23 to 0.28 % |
| q3 at 32, 36 ns, q4 at 4.592 GHz | 0.29, 0.20 % | 0.29, 0.20 % |
| q4 at 24, 28, 32, 36 ns, there | 1.49, 1.15, 0.86, 0.61 % | 1.87, 1.23, 1.02, 0.84 % |
| q4 at its apex, 12 MHz from q3: q3, q4 | 0.72, 2.40 % | 0.55, 1.07 % |
| q1 at 24, 28 ns | 0.11, 0.07 % | 0.34 to 0.43, 0.28 % |

The study puts q4 at 4.515 GHz; the benchmarks had ended at 4.518 GHz. **Not explained:** q1 at the short pulses, three to four times
too low, though the measured kick of its 1-2 line (0.11 rad) is what the study says (0.108).

2X2Q, all four driven at 28 ns: only q1 suffered (0.11 +- 0.04 % a gate). The study finds the same qubit alone, from q3's drive 42 MHz
from q1's 1-2 line; the size, 0.10 %, rests on an assumed crosstalk of 0.1. ZZ at the standing biases: -3.7, -5.2, -7.3 kHz against
-4.6, -6.5, -8.5 measured.
