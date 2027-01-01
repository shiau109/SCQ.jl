# readout_limit

How many photons a readout may use. The drive in the resonator shifts the levels of the qubit, and at some powers the qubit's level meets
a high one that is several drive photons away. The readout then throws the qubit there, mostly out of 1 (measurement-induced state
transitions). At which power depends on the offset charge, and the offset charge wanders and jumps. So a power that is fine now may
ruin the readout ten minutes later. This study plays the readout pulse at every power and every offset charge and reports where it is safe.

```powershell
julia -t auto studies/readout_limit/run.jl    [<case-dir>]    # half a minute for 36 powers, 41 offset charges and 16 levels
julia         studies/readout_limit/export.jl [<case-dir>]
```

`mist` follows one readout in time and says into which Floquet mode the qubit goes. This study asks only where the qubit is after the pulse,
which is much faster, and it knows Purcell filters and SCQO's pulses.

## What it reports

For the qubit in 0 and in 1, the photons (steady, with the qubit in 0) up to which at most `lost` of the shots are moved:

- **averaged over the offset charge:** what a readout loses over hours. Set the power by this one.
- **at every offset charge of the axis:** no bad spells either. It can be half as many photons, because narrow resonances reach far down
  at a few offset charges, and a finer axis finds narrower ones.

Beside them the level that takes the first shots, and how many photons of the drive make up the difference. With a `calibration` of the
resonator both limits are given in dBm as well.

## Task

`example/task.toml` shows every section.

| section | keys |
|---|---|
| `[read]` | `qubit`, `resonator`; optional `freq` of the tone, halfway between the resonances of 0 and 1 when left out |
| `[pulse]` | SCQO's readout pulse, as in `readout_neighbours`. An overshoot at the start counts: its peak is what the qubit sees |
| `[power]` | `photons`: the plateaus to try. A plateau that is safe between two that are not does not count |
| `[charge]` | optional `ng`; 0 to 0.5 in 21 steps when left out, and the pattern repeats beyond |
| `[limit]` | optional `lost` (0.01) |
| `[drive]` | optional `amp_step` (0.005 GHz) and `stark = { photons, shift }` |
| `[field.<resonator>]` | optional `f_r`, `chi`, `kappa` or `filter`, `calibration`, as in `readout_neighbours` |

- **`stark`**: that the 0-1 line moves by `shift` at so many photons, with the qubit in 0. The study then takes the drive on the qubit from
  this shift and not from the twin's coupling. Use it when you have it: errors of the photon number drop out.
- **The model.** `Charge(ncut, nlevels)`, or there is no offset charge. 16 levels gave the limits of 20 for Ej/Ec = 95. The report warns when
  the highest level takes part near the limit.

## Output

`output/results.h5`: `lost` (power x offset charge x prepared state), `population` (level x power x offset charge x prepared state), `worst` and
`average` (power x prepared state), `limit` and `limit_average` (prepared state), `limit_dbm` (at every offset charge, on average), `first_to_0`,
`first_ng_0` and the same for 1, `energy` (level x offset charge), `drive` (GHz for the root of one photon), `peak`.

## What is left out

- relaxation, and every element but the qubit: a coupler or a neighbour can take the excitation as well;
- the phase of the field while it settles off resonance (as in `mist`), and the photon number changing `chi`;
- harmonics of the junction, which move the high levels.

**Keep a margin: take a third off the photons.** On the chip below the strong resonances stood at 12 to 18 % less amplitude than here, 20 to 30 %
fewer photons.

## Checked against

- The Schrodinger equation solved in the lab frame: every population agrees to 1e-4.
- A separate program for the same chip: the same resonances, on a power axis that differs by what the two assume about the photons with the
  qubit in 1.
- Five readouts of one chip, December 2026, the qubit in 1, fifteen powers in turn for five minutes. The drive came from the Stark shift and the
  field from separate runs; nothing was fitted to the transitions. On average over the offset charge the study loses 5 % at 1.00, 0.97 and 1.18
  of the measured amplitude for the three qubits that lose so much. Of the two others one stays below 5 % in the study as well; the other is
  given 5 % where 3 % were measured. With the qubit in 0 two of the five lost more than 5 % at the highest power tried, where the study
  still gives less than 1 %: late there as well.
