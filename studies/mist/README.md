# mist

Measurement-induced state transitions: a transmon driven by the photons of its own readout. How the
two stages work, what is cached and which approximations are made is in [WORKFLOW.md](WORKFLOW.md).

```powershell
julia -t auto studies/mist/run.jl <case-dir>
julia studies/mist/export.jl <case-dir>
```

| section | keys |
|---|---|
| `[mist]` | `qubit`, `resonator`, `f_drive` (GHz) |
| `[floquet]` | `amp_step` (GHz); `reference`: `"adiabatic"` and/or `"bare"` |
| `[pulse]` | `shape`, `Du`; `ti`, `first`, `third`, `phase_correction`. Leave the section out for a constant drive |
| `[photons]` | instead of a drive, a square photon number: `Du`; `ti`, and `rise` (ns) or `slope` (photons/ns) |
| `[field]` | optional measured values that replace the twin's predictions: `f_r` (qubit in 0), `chi`, `kappa` |
| `[time]` | `stop` (ns), `period_multiplier` (a sample every so many drive periods) |
| `[sweep]` | `mode` = `"grid"` with `[sweep.grid]` axes, or `"list"` with `[[sweep.list]]` points, over `ng` and `eps` (drive rate, GHz) or `photons`; `overwrite` = `ask`, `skip` or `force` |

`templates/` has the paper's readout pulse and a run with given photon numbers. `plot_mist.ipynb` looks at
one result in detail; it also reads results from before 2026-12-13.
