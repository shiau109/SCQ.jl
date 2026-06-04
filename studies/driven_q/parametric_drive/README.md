# driven_q / parametric_drive

Flux-modulated (parametrically driven) transmon coupled to a resonator.
Category `driven_q`: flux-driven qubit + resonator + coupling. Supports
single-run and sweep, with sim modes `array` / `full` / `effective`.
See `../../../CONVENTIONS.md`.

- `run.jl` / `export.jl` -- case-dir compute / figures
- `workflow.jl` -- `run_parametric` (module `ParametricStudy`), on `using SCQ`
- `parametric_drive.ipynb` -- interactive entry (FFT spectra, flux plots, etc.)
- `example/` -- env-check case dir (single short run; raise `[time].t_end`,
  add a `[sweep]` block, and set `[simParams]` dims for real runs)

```bash
julia studies/driven_q/parametric_drive/run.jl
julia studies/driven_q/parametric_drive/export.jl
```
Toggle single vs sweep by adding/removing the `[sweep]` block in the task config.
