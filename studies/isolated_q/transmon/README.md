# isolated_q / transmon

Compares the exact charge-basis transmon spectrum to the Duffing (Kerr
oscillator) approximation. Category `isolated_q`: needs only transmon (qubit)
parameters. Reference conventions: `../../../CONVENTIONS.md`.

## Files
- `run.jl`        compute entry (case dir -> output/results.h5)
- `export.jl`     figures from output/ (plotting + HDF5 only)
- `workflow.jl`   compute (module `TransmonStudy`), built on `using SCQ`
- `transmon.ipynb` interactive entry (full exploration / publication figures)
- `example/`      bundled case dir (env-check): device_config.toml + task_config.toml

## Run
```bash
julia studies/isolated_q/transmon/run.jl            # env-check (bundled example/)
julia studies/isolated_q/transmon/export.jl
julia studies/isolated_q/transmon/run.jl  /path/to/case   # real run (external case dir)
```
A case directory holds `device_config.toml` + `task_config.toml`; results go to
`<case>/output/`.
