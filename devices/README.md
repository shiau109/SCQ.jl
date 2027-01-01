# Example devices

Each folder is a digital twin directory (`docs/design/digital_twin.md`, sec. 5) that holds only a
`design.toml`. The bundled study examples run on them. The twin of a real chip lives with the
chip's reports, in `scq-reports/reports/<chip>/twin/`; a task names either one by its path.

| device | what it is | used by |
|---|---|---|
| `paper_q1`, `paper_q2` | a fixed transmon and its readout resonator (MIST paper runs) | `mist`, `floquet_hybridization`, `qr_coupling`, `readout_pulse_shaping`, `transmon_spectrum` |
| `two_transmon` | a tunable and a fixed transmon, coupled | `qq_coupling` |
| `star_3q1r` | three tunable transmons around a hub, and a resonator | `transfer` |
| `chain_3q1r` | three tunable transmons in a row and the resonator of the middle one | `trotter_chain` |
| `two_qubit_coupler` | two fixed transmons and a tunable coupler | `transfer` |
| `feedline_3q3r` | three fixed transmons, each with its own readout resonator | `readout_neighbours`, `readout_limit` |
| `flux_qubit_resonator` | a tunable transmon below a resonator | `transfer` |

All values are in GHz and ns. The old `devices_config/` files held angular frequencies (rad/ns)
under the name GHz; the numbers here are those divided by 2 pi.
