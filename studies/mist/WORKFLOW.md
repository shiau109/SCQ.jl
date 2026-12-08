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
                      #   (n_steps is hashed but unused: adaptive sesolve over one period)
cfg.pulse             # PulseShapeParams kwargs, or nothing
cfg.photon            # (shape, ti, Du) of a directly given n(t), or nothing
cfg.time              # stop_time, period_multiplier (positive integer)
cfg.sweep             # mode, overwrite_policy, level_key, grid?, list?
```

A canonical example with every section: `task_config_example/paper_q1_v2_example.toml`.

### Where n(t) comes from

The transmon sees the charge drive `A_q(t) = 2 g |alpha(t)|`, so only the
intracavity photon number `n(t) = |alpha(t)|^2` matters (the phase of alpha
is dropped: the drive is `A_q(t) cos(omega_d t)`, the same convention as the
Floquet basis). Three sources:

| Task block | n(t) | Second sweep axis |
|---|---|---|
| `[pulse]` | solved from the shaped resonator drive; `|g>` / `|e>` differ by `2 X_eff` | `transmission_amp` (drive epsilon, GHz) |
| neither | closed-form ring-up of a constant drive, same for both inits | `transmission_amp` |
| `[photon]` | given directly: square `n_photon` on `ti <= t < ti + Du`, 0 elsewhere, same for both inits | `n_photon` (plateau photon number) |

`[photon]` and `[pulse]` are mutually exclusive. With `[photon]` the window
is `[time].stop_time` and the drive's amplitude, `X_eff` and `kappa_c` are
unused. The edges are instantaneous by default; `rise = <ns>` ramps n(t)
linearly over `[ti, ti + rise]` and `[ti + Du, ti + Du + rise]` (`Du` stays
the width at half height). `slope = <photons/ns>` in place of `rise` fixes
the ramp rate instead, so each point ramps over `n_photon / slope` and the
avoided crossings below the plateau are passed at the same dn/dt for every
plateau height. Jumps and ramp kinks are given to the solver as
`tstops`. Example: `task_config_example/paper_q1_photon_square.toml`.

### Sweep modes

- **grid** — Cartesian product of `(n_g, <level>)` axes, where `<level>` is
  `transmission_amp` or `n_photon` (`cfg.sweep.level_key`). Produces a
  single shared `floquet.h5` and a packed `summary.h5` (level axis stored
  as `<level>_axis`).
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
  dispersive shift `X_eff`, waveguide `kappa_c`, etc., except through
  `amp_grid`, whose top follows the largest drive of the sweep.

- `mist_params_hash(cfg)` — broad. Hashes everything sweep-relevant
  (qubit, resonator, coupling, drive, waveguide, floquet, pulse, time,
  sweep). Used on `evolution.h5`, `populations.h5`, `summary.h5`.

**Why two hashes?** Editing only Stage-B knobs (e.g. tweaking the pulse
envelope, sweeping a different `period_multiplier`, changing `X_eff`)
must NOT invalidate the expensive Floquet diagonalisation. The narrow
hash makes that hold by construction.

**A kept `floquet.h5` keeps its own amp grid.** On a cache hit, or a hash
mismatch kept under `"skip"` / `"ask"`, the projection pairs the stored
modes with the `charge_amp_grid` stored in the same file, with a warning
when it differs from the grid the current config would build.

**Neither hash sees the code.** After a code change that alters results,
rerun the task with `overwrite_policy = "force"`: both stages, so the
Floquet basis and the evolutions come from the same code.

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
    └── point_NNN_ng_<…>_amp_<…>/   # ..._n_<…>/ when sweeping n_photon
        ├── floquet.h5              # per-point Floquet basis
        ├── evolution.h5
        ├── populations.h5
        └── plots/                  # PNGs from the inspect cells
```

Per-point folder names encode `(point_idx, n_g, transmission_amp |
n_photon)` so a listing is self-documenting. See `MISTStorage.point_paths`.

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
- **Pulse vs constant drive vs given n(t)**: if `[pulse]` is present in
  the task TOML, the projection sweep simulates `|g⟩` and `|e⟩`
  trajectories with the resonator detuned by `0` and `-2·X_eff`
  respectively (matches the dispersive readout convention). With
  `[photon]`, both inits use the given square n(t). With neither, both
  inits use a single `coherent_resonator_field` from `ResonatorWaveguide`.
- **Per-point amp grid (list mode)**: each list point's `floquet.h5`
  carries only the amp range it actually needs
  (`charge_amp_grid_for_point`). Adding or editing one list entry
  invalidates only that point's file.
- **Shared amp grid (grid mode)**: a single grid sized to the sweep
  maximum is used for all `n_g`, so the grid `floquet.h5` covers every
  point at once.
- **Amp grid top**: grids run `0 : charge_amp_step : A`, with `A` the
  first step at or above the largest `2 g |alpha(t)|` over the sample
  times, so every sample is within half a step of a grid point (the
  projection picks the nearest one). For a constant detuned drive that
  maximum includes the ring-up overshoot.

### Known approximations

- **Nearest-grid-point projection.** A sample is projected onto the
  Floquet modes at the grid point nearest `A_q(t)`, not at `A_q(t)`
  itself. Where two populated modes change quickly with `A`, the mismatch
  shows up as a beating between them on a constant plateau, with an
  amplitude proportional to `|A_grid - A_q|`, up to half a step. Plateau
  averages are unaffected. Example: paper_q1 PhotonSquare, `n_g = 0.37`,
  `n = 2075.2`, `|g⟩`. With the grid point 0.038 from `A_q` the two modes
  beat with a peak-to-peak of 0.085, and with it 0.025 away, 0.056. When
  populations at single sample times matter, refine `charge_amp_step`.
- **The phase of alpha is dropped.** The transmon sees
  `A_q(t) cos(omega_d t)`, so the sesolve and the Floquet basis agree with
  each other. In a detuned transient, however, the phase of alpha drifts,
  which shifts the drive frequency the transmon actually sees: about
  0.4 Delta at the crossing in the constant detuned-drive case checked. The
  size of its effect on the populations has not been measured.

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
| `studies/mist/workflow.jl` | **Study workflow** (not in package): `compute_floquet_basis`, `run_projection_sweep`, `run_mist_task` |
| `studies/mist/run.jl` / `export.jl` | Script entries (compute / export) |
| `studies/mist/run_mist.ipynb` / `plot_mist.ipynb` | Interactive entries |
