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

## Task

`task.toml` of `example/` shows every section. `[anchor]`, `[map]` and `[spread]` (`draws = 48`,
`seed = 1`) are optional. A search range runs from the idle outwards; the coupler's from weak to strong.

The version needs the coupler and its couplings. They are calibrated in a plan stage of their own, with
the qubits' `Ej_max` as `locals` (`docs/getting-started.md`).

## Output

`output/results.h5`: `square` and `gate` (moving, coupler; V), `gate_phase`, `gate_kept`, `gate_own_*` (each
member's own phase, which a virtual Z takes back), `gate_kept_*` (a single excitation that stayed), the two maps,
`draws`, `near_*`, `anchor_*`.

## What is left out

- decoherence, and every element that is not in `[model]`;
- the delay between the two lines and their distortion: the pulses arrive as asked;
- anything that makes a volt of pulse differ from a volt of standing bias. Amplitudes are in the volts of
  the runs the twin was fitted to (`docs/design/digital_twin.md`, sec. 9.4).

## Checked against

2X2Q, 2026-12-28, in volts at the output (the older Qblox runs converted before the fit). The gates had been
tuned on the chip; the twin had not seen them.

| pair | study, with edges (V) | uncertainty (mV) | tuned on the chip (V) |
|---|---|---|---|
| q2-q3 | 0.0997, -0.1259 | 1.7, 5.6 | 0.1010, -0.1180 |
| q1-q2 | 0.0792, -0.0718 | 1.9, 8.5 | 0.0806, -0.0745 |

On q3-q4 the measured map did not fit the model of the pair, and no gate was found: the study says where a
gate should be, not that there is one.
