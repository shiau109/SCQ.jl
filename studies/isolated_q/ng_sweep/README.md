# isolated_q / ng_sweep

Transmon charge dispersion: eigenvalues vs gate charge `n_g`. Category
`isolated_q` (qubit params only). See `../../../CONVENTIONS.md`.

- `run.jl` / `export.jl` -- case-dir compute / figures
- `workflow.jl` -- `run_ng_sweep` (module `NgSweepStudy`), on `using SCQ`
- `ng_sweep.ipynb` -- interactive entry (full / publication figures)
- `example/` -- bundled env-check case dir

```bash
julia studies/isolated_q/ng_sweep/run.jl      # env-check
julia studies/isolated_q/ng_sweep/export.jl
```
