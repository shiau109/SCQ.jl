# readout_neighbours

What reading one qubit does to the others. The readout resonators of a chip hang on one feedline, so the tone for one of them reaches
every other one, off its resonance. Hardly any photon stays there, but the edges of the pulse make the resonator ring at its own
frequency. Those photons turn the phase of its qubit, which an echo takes back, and dephase it, which nothing takes back. It matters
when a qubit is read in the middle of a circuit.

```powershell
julia studies/readout_neighbours/run.jl    [<case-dir>]    # seconds
julia studies/readout_neighbours/export.jl [<case-dir>]
```

The report gives, for every neighbour, the phase and the chance of a phase flip, `(1 - coherence left) / 2`, after one readout and the
wait behind it. `[scan]` puts a lower step at both ends of the pulse (SCQO's `ringup_s`, `ringup_ratio`, `ringdown_s`,
`ringdown_ratio`) and says which one disturbs the worst neighbour least, and what it costs the readout.

**The rule behind it.** A step at half height splits each edge into two that are `step` ns apart. At a distance d from the tone their
ringing cancels when `step * d` is 1/2, 3/2, 5/2, ...: 5.5 or 16.5 ns for a resonator 91 MHz away. The report lists these times.

## Task

`example/task.toml` shows every section.

| section | keys |
|---|---|
| `[read]` | `qubit`, `resonator`; `photons` (steady, qubit in 0) or `dbm` at the instrument; optional `freq` of the tone, halfway between the resonances of 0 and 1 when left out |
| `[neighbours]` | `<qubit> = "<its resonator>"` for each |
| `[pulse]` | `length`; optional `edge` (how fast the instrument really rises, 1 ns), `ringup`, `ringup_ratio`, `ringdown`, `ringdown_ratio`; ns, inside `length` |
| `[wait]` | `after` (ns, 300); optional `x180`: when the neighbours get one, counted from the start of the pulse |
| `[scan]` | `steps` (ns), `ratios` (0.5) |
| `[field.<resonator>]` | optional measured values in place of the twin's: `f_r`, `chi`, and `kappa` or `filter`; `calibration` |

Two measured things change the answer several times over:

- **`filter = { freq, kappa, j }`**: the resonator's own Purcell filter. `f_r` and `chi` stay what one sees, behind the filter. Without
  it the line width is taken to be one number. A fit of a readout with one line width then asks for late copies of the pulse (SCQO's
  `readout_photons` reports two "line echoes"): those are the filter. Do not add them to it.
- **`calibration = { photons, dbm, tone }`**: how many photons a tone of that power and frequency puts into this resonator, qubit in 0. The same
  power does not arrive everywhere alike: the waves at two resonators of one chip differed by a factor of three. With a calibration of
  the read resonator and of a neighbour the study takes the ratio from them; otherwise it says that it assumes 1.

## Output

`output/results.h5`: per `neighbour` `f_r`, `chi`, `kappa`, `wave` (power against that at the read resonator), `peak` (photons), `phase` and `flip`
without x180s, `phase_x180` and `flip_x180` with them; `photons`, `left` (in the read resonator at the end); `scan_flip` and `scan_phase`
(neighbour x step x ratio), `scan_signal` (how far apart the two states of the read qubit are, against no step) and `scan_left`.

## What is left out

- everything but the resonators' own fields: a neighbour that couples to the resonator that is read, or is driven directly;
- the readout's effect on its own qubit, and the photon number changing `chi` (`mist`);
- what the read qubit's state does to the wave that travels on to the others.

## Checked against

- A master equation of the qubit, the resonator and the filter: the coherence agrees to 3e-4.
- A chip of five qubits, December 2026, one of them read with three pulses, the phase flips of the four others measured. Resonators,
  filters and photon numbers came from separate runs and nothing was fitted to the flips. The one neighbour that suffers came out at
  0.97 and 1.17 of the measured flip with two square pulses; with a step of half height at both ends the study says that the flip
  disappears, and it did. The three others came out within 2.3 times the uncertainty of the runs.
