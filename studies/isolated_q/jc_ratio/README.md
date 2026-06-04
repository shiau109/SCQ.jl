# isolated_q / jc_ratio

Transmon frequency and anharmonicity vs `Ej/Ec` ratio: exact charge-basis vs
Duffing approximation. Category `isolated_q`. See `../../../CONVENTIONS.md`.

- `run.jl` / `export.jl` -- case-dir compute / figures
- `workflow.jl` -- `run_jc_ratio` (module `JCRatioStudy`)
- `jc_ratio.ipynb` -- interactive entry (full / publication figures)
- `example/` -- env-check case dir

```bash
julia studies/isolated_q/jc_ratio/run.jl
julia studies/isolated_q/jc_ratio/export.jl
```

NOTE: the original notebook referenced `devices_config/APS.toml` (missing); the
bundled `example/` uses `paper_q1` parameters so it runs.
