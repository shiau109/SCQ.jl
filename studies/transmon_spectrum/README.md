# transmon_spectrum

Exact transmon eigen-spectrum swept over a user-chosen variable -- the gate
charge `ng` or the `Ej/Ec` ratio -- with the Duffing-approximation spectrum as
an overlay reference. Absorbs the old `ng_sweep` and `jc_ratio` studies into
one code path: only the axis moves, the observable (the spectrum) stays the same.
Required device parameters (former category `isolated_q`): one transmon
component with `Ec`, `Ej`, `ng`. See `../../CONVENTIONS.md`.

- `run.jl` / `export.jl` -- case-dir compute / figure (spectrum vs swept variable)
- `workflow.jl` -- `run_transmon_spectrum` (module `TransmonSpectrumStudy`)
- `example/` -- env-check case dir (device_config.toml + task_config.toml)

```bash
julia studies/transmon_spectrum/run.jl
julia studies/transmon_spectrum/export.jl
```
No argument runs the bundled `example/`; pass an external case directory for
real runs. Units GHz (hbar = 1).

## Config knobs (task_config.toml)

- `[target].active_component` -- which `[components.<name>]` of the device to use
  (must be `type = "transmon"` with `Ec`, `Ej`, `ng`).
- `[simParams.<name>]` -- `n_charge_cut` (charge basis -N..+N),
  `n_energy_cut` (levels kept / plotted).
- `[sweep]` -- `variable = "ng" | "ej_ec_ratio"`, `min`, `max`, `length`.
  For `"ej_ec_ratio"`, `Ej = ratio * Ec` with `Ec` held fixed. Omit the whole
  `[sweep]` block to evaluate a single nominal point at the device `ng`.

## Outputs

- `<case>/output/results.h5` -- `sweep_vals`, `eigenvalues` (n x n_levels),
  `eigenvalues_duffing`, attribute `variable`; energies relative to E_0.
- `<case>/output/plots/transmon_spectrum.png` -- solid = exact, dashed = Duffing,
  one color per level (written by `export.jl`).
