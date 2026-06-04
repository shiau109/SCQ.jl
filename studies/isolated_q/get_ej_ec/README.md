# isolated_q / get_ej_ec

Device-DESIGN study: given a target `f01` and anharmonicity, fit the transmon
`Ej`, `Ec` from the exact charge-basis spectrum. Category `isolated_q`.
See `../../../CONVENTIONS.md`.

This is the one study with **no input device config** -- it produces device
parameters. Its case dir holds only `task_config.toml` (the fit targets); `run.jl`
writes `output/results.h5` and a ready-to-use `output/device_config.toml`.

- `run.jl` / `export.jl` -- fit / plot fitted Ej,Ec vs n_g
- `workflow.jl` -- `fit_transmon_params`, `get_ej_ec_band` (module `GetEjEcStudy`)
- `get_ej_ec.ipynb` -- interactive entry
- `example/` -- env-check case dir (task_config.toml only)

```bash
julia studies/isolated_q/get_ej_ec/run.jl
julia studies/isolated_q/get_ej_ec/export.jl
```
