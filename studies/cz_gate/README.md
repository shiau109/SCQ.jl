# cz_gate

Where a flux-activated CZ sits on a pair with a tunable coupler, before anybody has made one, and from
which amplitudes to start tuning it.

One member (`moving`) is pulsed until |11> meets |2,0>; the coupler is pulsed to switch the exchange
on. After one full swing |11> is back with a phase of pi. All amplitudes are volts of pulse on top of
the standing bias, as SCQO's `pair_cz_flux_map` sweeps them.

```powershell
julia -t auto studies/cz_gate/run.jl    <case-dir>    # about a minute with 48 draws and 8 threads
julia         studies/cz_gate/export.jl <case-dir>
```

## What it computes

1. **Anchor.** The device is moved so that the f01 of both members, at the standing biases and in this
   model, are the ones measured today (`anchor`). The report says by how many sigma of the calibration
   each parameter moved; several sigma means that the twin no longer describes the chip.
2. **A square pulse:** the resonance (least splitting of the two states that share |11> and |2,0>) and
   the coupler amplitude at which that splitting is 1/length. This is what a flux map shows.
3. **Its uncertainty:** the same for `draws` devices sampled from the covariance of the twin version,
   each anchored to the same f01. A `design` version has no covariance and gives no draws.
4. **The real pulses,** with raised-cosine edges: a map of the conditional phase and of the |11> kept, and
   on the line of phase pi the point that keeps the most. Start the fine tuning here: the edges take
   coupling time away, so the coupler amplitude is larger than on the square map.
5. **Neighbours:** how far the f01 and f12 of every other transmon are from the moving member at the gate.
6. **Real lines,** when the task says how they answer (`[lines]`): step 4 with the pulses as they arrive, and on request
   - how well the delay between the two lines must be right (`delays`);
   - how a gate changes after another pulse or a train of gates (`[after]`), read as SCQO's `pair_cz_gap_phase` reads it;
   - which pulse of the opposite sign behind the gate takes that away (`[scan]`).
7. **Random circuits** (`[circuits]`): the error per Clifford that a benchmark of this gate should read, how much of it each cause
   makes, and the virtual Zs that circuits want.

## Task

`task.toml` of `example/` shows every section. `[anchor]`, `[map]` and `[spread]` (`draws = 48`,
`seed = 1`) are optional. A search range runs from the idle outwards; the coupler's from weak to strong.

### Lines (`example_lines/task.toml`)

| section | keys |
|---|---|
| `[lines]` | `moving`, `coupler`: `{ delay = ns, tails = [[A, tau], ...] }`; `delays`: added to the coupler's delay; `settle`: ns after the pulses that still belong to the gate (12) |
| `[after]` | `gaps` (ns), `first` (`"cz"`, `"qubit"`, `"coupler"`), `before`: gates in the train (20) |
| `[counter]` | `ratio`, `length`, `edge`: a pulse of `-ratio` times the gate's, played with the gate from then on |
| `[scan]` | `ratios`, `lengths`, `edge`: counter pulses to compare |

From a cryoscope run of SCQO, ready to paste (`measured.jl`; three exponentials, and the filter you will use in front):

```powershell
julia studies/cz_gate/lines_from_run.jl <run folder> --filter "-0.0315,53.8"
```

`--tail <run folder>` adds the slow end from a `qubit_ramsey_flux_tail` run, which a cryoscope's window is too short to see.

A tail is SCQO's: a step comes out as `1 + sum(A exp(-t/tau))`, so A < 0 is a line that is slow and leaves flux of the same
sign behind a pulse. Give what is left BEHIND the filter in use. Two exponentials are too few for a line that creeps from 2 to
200 ns: on 2X2Q they missed the memory at gaps of 16 to 48 ns, three showed it.

`[scan]` reports what the best single virtual Z cannot take back over all gaps, after no gate, one and `before`. Two rules that it
shows:

- A tail that is slow against the gate wants equal areas (`ratio * length` = the gate's length, a net-zero pulse in effect); one of
  the gate's own length or shorter wants less.
- The counter pulse only adds phase while the coupler is off. Next to a ratio of 1 the moving member stands on the same
  resonance on the other side of its apex, and a coupler pulse that ends late then leaks.

The added time costs T1 and T2. `[circuits]` weighs the two; the counter pulse that leaves the least phase is often not the best.

### Random circuits (`example_circuits/task.toml`)

When is a gate as good as it gets, and what is worth working on? `[circuits]` plays random two-qubit Cliffords with the gate, the
same way as SCQO's `pair_rb` (its gate set and its decompositions: 1.5 gates and 3.12 layers of pulses a Clifford), and fits
the same decay.

| key | meaning |
|---|---|
| `pulse` | length of one layer of single-qubit pulses (ns) |
| `t1`, `t2` | of both members (ns); `t2` is an echo's |
| `t2star` | optional: a Ramsey's. What it loses beyond the echo is taken as slow noise, constant in one shot |
| `t1_gate` | optional: T1 of the moving member where the gate holds it, when it differs |
| `flux_noise` | optional: slow flux noise of the moving member (Phi0), which turns its phase during the gate |
| `pulse_error` | optional: average error of one single-qubit pulse, both members driven at once. What T1 and T2 make of it is taken off |
| `measured` | optional: a benchmark's error per Clifford, or `[error, uncertainty]`; the study says how much is not explained |
| `depths`, `sequences`, `draws`, `seed` | optional: the circuits (`pair_rb`'s defaults) and how many settings of the slow noise each sees |

The report lists every cause twice: the error it makes alone, and what the gate would gain without it. **When T1 and T2 alone come
near the whole, stop tuning:** a shorter gate or shorter pulses help, calibration does not. The virtual Zs are given as a difference
from those of a gate with nothing before it, with SCQO's sign; the error without that change stands beside it, and with a slow
line it is several times larger.

How the lines enter: the phases that a gate gets from one earlier gate, at a list of gaps (step 6), add up over all earlier
gates; between gates the flux that is left shifts the idle pair. Against one simulation of a whole string of five gates the sum is
right to 0.04 rad.

The version needs the coupler and its couplings. They are calibrated in a plan stage of their own, with
the qubits' `Ej_max` as `locals` (`docs/getting-started.md`).

## Output

`output/results.h5`: `square` and `gate` (moving, coupler; V), `gate_phase`, `gate_kept`, `gate_own_*` (each
member's own phase, which a virtual Z takes back), `gate_kept_*` (a single excitation that stayed), the two maps,
`draws`, `near_*`, `anchor_*`. With lines: `delay_*`, `after_*` (first pulse x gap), `scan_*` (length x ratio; `scan_own`
also x gap x one gate or the train). With circuits: `circuit_epc` (error, its uncertainty), `circuit_floor` (T1 and T2 alone),
`circuit_cause` with `circuit_alone` and `circuit_without` (the error that is left when the cause is gone), `circuit_virtual_z` (moving, other),
`circuit_epc_isolated_z`, `circuit_clifford` (ns), `circuit_gates`, `circuit_change` (|01>, |10>, |11> x `circuit_gap`), `scan_epc`
(length x ratio). Phases are modulo 2 pi: a change beyond pi comes back with the wrong sign. SCQO reports
its phases with the opposite sign.

## What is left out

- every element that is not in `[model]`, and decoherence outside `[circuits]`;
- in `[circuits]`: |11> that comes back from where it was lost, or that a gate loses because of the one before it; neighbours, which
  enter only through `pulse_error`; and errors of the readout, which do not change an error per Clifford;
- the lines, unless `[lines]` gives them: the pulses then arrive as asked;
- anything that makes a volt of pulse differ from a volt of standing bias. Amplitudes are in the volts of
  the runs the twin was fitted to (`docs/design/digital_twin.md`, sec. 9.4).

## Checked against

2X2Q, 2026-12-28, in volts at the output (the older Qblox runs converted before the fit). The gates had been
tuned on the chip; the twin had not seen them.

| pair | study, with edges (V) | uncertainty (mV) | tuned on the chip (V) |
|---|---|---|---|
| q2-q3 | 0.0997, -0.1259 | 1.7, 5.6 | 0.1010, -0.1180 |
| q1-q2 | 0.0792, -0.0718 | 1.9, 8.5 | 0.0806, -0.0745 |

Lines, on runs of 2026-12-27, with nothing fitted to them (the lines from cryoscopes without a filter; the coupler's taken to be
the moving member's; delays from `qubit_xyz_delay`):

- **The delay.** |11> kept by one q1-q4 gate with the coupler's delay set to 58, 62, ... 82 ns: study 0.70, 0.87, 0.86, 0.89, 0.97,
  0.98, 0.89; measured 0.59, 0.83, 0.82, 0.85, 0.96, 0.96, 0.90. On q1-q2, 64 to 79 ns: 0.90, 0.96, 0.98, 0.97, 0.97, 0.91;
  measured 0.86, 0.94, 0.98, 0.96, 0.97, 0.81. The best delay is about 4 ns more than the moving member's own.
- **The gate before it.** q2's extra phase after its own pulse, six gaps at three filters: the hump at 16 to 48 ns and its change
  with the filter agree; the rms difference is 0.10 rad, of 0.18 rad measured. At gap 0 the study is 0.12 to 0.23 rad too high.
  The scatter of the cryoscope alone makes the prediction uncertain by 0.16 rad there.

A counter pulse was played on a chip on 2026-12-30: with the line's filter off it took most of the memory away and the error per
Clifford fell; behind a good filter that error rose a little. Both as the study says.

Random circuits, December 2026: eight gates of two chips, T1 and T2 measured beside the benchmarks, single-qubit errors and lines
(on one chip the gap phases themselves) within three days of them, nothing fitted to them. The error per Clifford came out at 0.85
to 1.01 of the measured one, and on both chips the gates in the right order.

On q3-q4 the measured map did not fit the model of the pair, and no gate was found: the study says where a
gate should be, not that there is one.
