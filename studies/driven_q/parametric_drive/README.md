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

## Virtual experiment -> scqat estimator

A `omega_flux` / `omega_m` *frequency sweep* is a virtual experiment: it
synthesizes the same observable a real device run measures, the qubit |1>
population `rho_11(t)` at each driving frequency. `export_fake_data(case)` in
`export.jl` (run automatically by `julia export.jl <case>` on a frequency sweep)
writes `output/ds_sim.h5` in the experiment's shape:

```
rho_11            : (driving_frequency, driving_time)   # P(|e,0>) + P(|e,1>)
driving_frequency : (driving_frequency,)  Hz            # angular sweep / 2pi * 1e9
driving_time      : (driving_time,)       ns
```

The Python side (repo `SCqubit-analysis-tool`, env with `scqat`) then runs the
**same** estimator used on hardware -- no sim-specific code path:

```bash
python examples/parametric_drive/run_decoherence_on_sim.py <case>/output/ds_sim.h5
```

`scqat.workflows.parametric_sim.load_parametric_sim_h5` reads `ds_sim.h5` into the
estimator's `(driving_frequency, driving_time, state)` contract and
`ParametricDriveDecoherenceEstimator` fits gamma / lambda / Delta and the
exceptional-point figure of merit `8*lambda^2/gamma^2` vs driving frequency.
