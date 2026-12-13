# transfer

Where an excitation goes in a network of coupled elements while something changes in time. The
evolution is in the lab frame with the full charge coupling; a flux that moves changes the frequency,
the anharmonicity and the coupling strength together (`SCQ.Dynamics`).

## Task

| section | keys |
|---|---|
| `[idle]` | `<element> = <bare f01 in GHz>`: parks tunable elements, instead of writing their flux in `[at]` |
| `[run]` | `excited` (list), `t_end`, `dt`; optional `dissipation` (T1, Tphi, kappa of the twin), `dressed` (start from the dressed state), `observe` = `"elements"` (level number of each) or `"levels"` (every product state) |
| `[[gate]]` | `coupling`, `t_on`, `t_off`: the coupling is on only in its windows |
| `[[step]]` | `element`, `t_on`, `t_off`, `f01` or `flux`: tuned there for a window |
| `[repeat]` | `count` equal steps of one element: `element`, `f01` or `flux`, `t_start`, `width`, `period`; `save_at` = `"t_off"` or `"period_end"`; `states = true` keeps the density matrices |
| `[[modulate]]` | `element`, `freq`, `f01_amp` or `flux_amp`, `phase`: a cosine at all times |
| `[sweep]` | `parameter` = `repeat.f01`, `repeat.flux`, `modulate.freq`, `modulate.f01_amp` or `modulate.flux_amp`; `values`, an axis |

`f01_amp` makes the frequency a pure cosine. `flux_amp` makes the flux one; about the sweet spot the
frequency then moves at twice `freq`.

## Examples

| case | shows |
|---|---|
| `example_gates` | q1 -> qe -> q3 by switching couplings between equal qubits |
| `example_steps` | the same with fixed couplings, tuning each qubit onto the hub |
| `example_repeat` | three equal operations against the tuned frequency, with the state after each |
| `example_coupler` | a swap between two qubits through a modulated coupler |
| `example_resonator` | a qubit and a resonator under flux modulation, against its frequency |

## Output

`expect` (observable x time, and x sweep), named by `labels`; for `"levels"` a label lists the levels in
the order of `elements`. `f01` of the moving elements. With `[repeat]`: `saved_expect`, and `saved_re` /
`saved_im` (matrix x operation x sweep). A sweep of `modulate.freq` with `observe = "levels"` also exports
`ds_sim.h5`, which scqat's parametric-drive estimator can analyse like a measurement.
