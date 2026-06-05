# MIST Workflow

Refactored MIST (Measurement-Induced State Transition) pipeline. This doc
captures the moving parts so future-you (or another contributor) can
extend the code without re-deriving the conventions.

---

## 1. Two-phase pipeline

A MIST run is split into two phases, named after **what they produce**
rather than their position:

| Phase | Function | Output | Hash |
|---|---|---|---|
| **Floquet basis** | `compute_floquet_basis` | per-`n_g` Floquet eigenvalues + tracked modes (`floquet.h5`) | narrow `floquet_params_hash[_grid]` |
| **Projection sweep** | `run_projection_sweep` | per-point `evolution.h5`, `populations.h5`, plus grid `summary.h5` | broad `mist_params_hash` |

`run_mist_task(cfg; …)` chains the two and returns
`(; floquet_basis, sweep_result, paths)`.

The split exists because the two phases have **different invalidation
domains** — see §3.

---

## 2. Configuration

A MIST task is described by **two TOML files**:

1. **Device** (`devices_config/<dev>.toml`) — physical model: components,
   couplings, drives, waveguides.
2. **Task** (`task_config_example/<task>.toml`, or a case dir's `task_config.toml`)
   — simulation method: truncations, Floquet block, pulse, time grid, sweep.

Combined via `SimulationConfig.load_mist_config(device_path, task_path)`,
which returns a NamedTuple `cfg` with these fields:

```
cfg.metadata          # experiment_name, etc. (ignored by hashes)
cfg.qubit             # physicsParams + simParams (Ec, Ej, ng, n_charge_cut, n_energy_cut)
cfg.resonator         # omega, kappa_i
cfg.coupling          # g, X_eff
cfg.drive             # omega_d, amplitude
cfg.waveguide         # kappa_c
cfg.floquet           # method, reference, charge_amp_step, n_steps / M_replicas
cfg.pulse             # PulseShapeParams kwargs, or nothing
cfg.time              # stop_time, period_multiplier
cfg.sweep             # mode, overwrite_policy, grid?, list?
```

A canonical example with every section: `task_config_example/paper_q1_v2_example.toml`.

### Sweep modes

- **grid** — Cartesian product of `(n_g, transmission_amp)` axes. Produces
  a single shared `floquet.h5` and a packed `summary.h5`.
- **list** — explicit `[[sweep.list]]` points. Produces one folder per
  point under `<task>/list/point_NNN_*/`, each carrying its own
  `floquet.h5`, `evolution.h5`, `populations.h5`, and `plots/`.

---

## 3. Hashing & caching policy

Every artifact carries a `params_hash` HDF5 attribute. Reruns compare it
against the current config and either reuse, overwrite, or prompt — driven
by `cfg.sweep.overwrite_policy` (`"ask" | "skip" | "force"`).

There are **two hashes**:

- `floquet_params_hash(cfg, n_g, amp_grid)` — narrow. Inputs:
  - `qubit.Ec`, `qubit.Ej`, `qubit.simParams`
  - `drive.omega_d`
  - the entire `floquet` block
  - the realized `n_g` and `amp_grid`

  Used on `floquet.h5` files. **Independent** of pulse, time grid,
  dispersive shift `X_eff`, waveguide `kappa_c`, etc.

- `mist_params_hash(cfg)` — broad. Hashes everything sweep-relevant
  (qubit, resonator, coupling, drive, waveguide, floquet, pulse, time,
  sweep). Used on `evolution.h5`, `populations.h5`, `summary.h5`.

**Why two hashes?** Editing only Stage-B knobs (e.g. tweaking the pulse
envelope, sweeping a different `period_multiplier`, changing `X_eff`)
must NOT invalidate the expensive Floquet diagonalisation. The narrow
hash makes that hold by construction.

---

## 4. Storage layout

```
<data_root>/<device_name>/<task_name>/
├── meta.json                       # human-readable sidecar
├── floquet.h5                      # grid mode only
├── grid/                           # grid mode only
│   ├── evolution/point_NNN_*.h5
│   └── populations/summary.h5
└── list/                           # list mode only
    └── point_NNN_ng_<…>_amp_<…>/
        ├── floquet.h5              # per-point Floquet basis
        ├── evolution.h5
        ├── populations.h5
        └── plots/                  # PNGs from the inspect cells
```

Per-point folder names encode `(point_idx, n_g, transmission_amp)` so a
listing is self-documenting. See `MISTStorage.point_paths`.

---

## 5. Conventions & rules

- **Units**: GHz / ns throughout (no auto-conversion). Energies follow
  `E = ħω` with `ħ = 1`.
- **No emoji**, no smart punctuation in source files, notebooks, or
  configs (see workspace `copilot-instructions.md`). Use ASCII `--`,
  `->`, `NOTE:`, etc.
- **`floquet.method = "propagator"` only** — the Shirley path of the
  unified Floquet API does not return `tracked_modes`, which the
  projection sweep needs.
- **Reference frame**: `floquet.reference = "adiabatic"` (default) tracks
  modes adiabatically across the amp grid; `"bare"` keeps the
  bare-state mapping at every step.
- **Initial states**: bare transmon eigenstates `|0⟩`, `|1⟩`. Stored
  under `init_00` / `init_01` in the HDF5 files.
- **Pulse vs constant drive**: if `[pulse]` is present in the task TOML,
  the projection sweep simulates `|g⟩` and `|e⟩` trajectories with the
  resonator detuned by `0` and `-2·X_eff` respectively (matches the
  dispersive readout convention). Without `[pulse]`, both inits use a
  single `coherent_resonator_field` from `ResonatorWaveguide`.
- **Per-point amp grid (list mode)**: each list point's `floquet.h5`
  carries only the amp range it actually needs
  (`charge_amp_grid_for_point`). Adding or editing one list entry
  invalidates only that point's file.
- **Shared amp grid (grid mode)**: a single grid sized to the sweep
  maximum is used for all `n_g`, so the grid `floquet.h5` covers every
  point at once.

---

## 6. Entry points

This study has two equivalent entries (see `README.md`):

- **Scripts (case-directory model):** `run.jl <case-dir>` computes,
  `export.jl <case-dir>` plots. The case dir holds `device_config.toml` +
  `task_config.toml`; results go to `<case-dir>/output/`. With no argument they
  use the bundled `example/` (environment check).
- **Notebooks (interactive):** `run_mist.ipynb` (compute) and `plot_mist.ipynb`
  (export). They `include("workflow.jl")` and drive the same functions.

Either way the flow is: load device + task config -> `run_mist_task(cfg;
data_root, device_name, task_name)` -> inspect via `read_grid_summary`,
`point_paths`, `read_populations`, `read_evolution`. Plots live in the per-point
`plots/` folder next to the data.

For a **new experiment**, copy `example/` to a new case directory (kept outside
the repo), edit its `task_config.toml`/`device_config.toml`, and point the entry
at it.

---

## 7. Adding a new feature — checklist

When extending the pipeline, ask:

1. **Does it change the Floquet spectrum?** If yes, add the new knob to
   `floquet_params_hash`'s input set. If no, leave it out so the cache
   survives.
2. **Does it change Stage-B output?** It is automatically covered by
   `mist_params_hash` (which hashes the full `cfg`).
3. **Does it persist new data?** Add a `write_*` / `read_*` pair in
   `MISTStorage.jl` and route through `overwrite_preflight!` so the
   ask/skip/force policy applies uniformly.
4. **Does it need a new path?** Extend `task_paths` / `point_paths` —
   keep filenames stable, since the hash lives in HDF5 attributes, not
   the filename.

---

## 8. Module map

The repo root is the `SCQ` Julia package; notebooks load everything with
`using SCQ` (which `@reexport`s the submodules below). Sources live under `src/`.

| File | Role |
|---|---|
| `src/SCQ.jl` | Package entry: includes + `@reexport`s all submodules (single `using SCQ`) |
| `src/SimulationConfig.jl` | TOML parsing only (no physics deps) |
| `src/components/bare/*.jl` | Atomic parameter structs |
| `src/components/composite/*.jl` | Composite components (TransmonResonator, ResonatorWaveguide) |
| `src/simulations/Floquet.jl` | Propagator / Shirley unified Floquet API |
| `src/simulations/QR_coupling/Semiclassical.jl` | Lab-frame & RWA sesolve, dressed-state analysis |
| `src/simulations/QR_coupling/MISTStorage.jl` | Paths, hashing, HDF5 I/O, overwrite preflight |
| `studies/driven_qr/mist/workflow.jl` | **Study workflow** (not in package): `compute_floquet_basis`, `run_projection_sweep`, `run_mist_task` |
| `studies/driven_qr/mist/run.jl` / `export.jl` | Script entries (compute / export) |
| `studies/driven_qr/mist/run_mist.ipynb` / `plot_mist.ipynb` | Interactive entries |
