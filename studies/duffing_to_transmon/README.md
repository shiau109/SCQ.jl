# duffing_to_transmon

Given a Duffing-oscillator target (`omega`, `alpha`), fit the exact transmon
(`Ej`, `Ec`) reproducing it across the gate charge `ng` in [0, 0.5] (the
charge-dispersion extremes), and compare the Duffing-model spectrum to the
exact transmon spectrum at `ng = 0` and `ng = 0.5`. A characterization helper:
it answers "which transmon realizes this Duffing qubit, and where does the
Duffing picture break". Absorbs the old `transmon` (Duffing vs exact spectrum)
and `get_ej_ec` (Ej/Ec vs ng) studies.
Required device parameters (former category `isolated_q`): one
`DuffingOscillator` component with `omega`, `alpha` -- NOT a transmon `Ec`/`Ej`
block (the fit produces those). See `../../CONVENTIONS.md`.

- `run.jl` / `export.jl` -- case-dir compute / figures
- `workflow.jl` -- `run_duffing_to_transmon`, `fit_transmon_params`
  (module `DuffingToTransmonStudy`)
- `example/` -- env-check case dir (device_config.toml + task_config.toml)

```bash
julia studies/duffing_to_transmon/run.jl
julia studies/duffing_to_transmon/export.jl
```
No argument runs the bundled `example/`; pass an external case directory for
real runs. Units GHz (hbar = 1).

## Config knobs (task_config.toml)

- `[target].active_component` -- which `[components.<name>]` of the device to
  use (must be `type = "DuffingOscillator"` with `omega`, `alpha`).
- `[simParams.<name>]` -- `n_charge_cut` (charge basis for the exact-transmon
  fit), `n_energy_cut` (number of levels compared across models).
- `[ng_grid].length` -- number of points on `ng` in [0, 0.5] for the fit curve.

## Outputs

- `<case>/output/results.h5` -- `ng`, `Ej`, `Ec` fit curves; `index`,
  `lambda_duffing`, `lambda_ng0`, `lambda_ng5` level spectra (relative to E_0);
  attributes `omega`, `alpha`, `Ej_ng0`, `Ec_ng0`, `Ej_ng5`, `Ec_ng5`.
- `<case>/output/plots/` -- `ej_ec_vs_ng.png`, `levels_duffing_vs_transmon.png`,
  `levels_difference.png` (written by `export.jl`).
