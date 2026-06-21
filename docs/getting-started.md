# Getting Started with SCQ.jl (running studies)

A hands-on, operator-level guide: go from a fresh checkout to a real simulation
run with figures, using the existing studies. This guide does **not** cover the
library API or writing new studies -- see [Where to go next](#11-where-to-go-next).

Units everywhere are **GHz** (frequencies/energies) and **ns** (times), with no
automatic factor of 2pi -- numbers are used as written.

---

## 1. What SCQ.jl is, and the mental model

SCQ.jl is a Julia toolkit for simulating transmon qubits and circuit-QED systems
(transmon characterization, qubit-resonator coupling, Floquet/driven analysis,
the MIST semiclassical readout pipeline, ...). The repo root **is** the `SCQ`
Julia package.

It has two layers:

- **`src/` -- the `SCQ` package (library).** Reusable primitives: component
  parameter structs, solvers, the TOML config loader, storage helpers. Stable.
- **`studies/<category>/<study>/` -- assembled workflows.** Each study wires
  library primitives into one specific simulation and exposes a thin entry you
  run. This is what you, as an operator, drive.

Every study runs the same config-driven pipeline:

```
device_config.toml  (the physics)            run.jl        export.jl
        +                          --------->  *.h5  ------->  plots/*.png
task_config.toml    (the method)             (compute)     (figures)
```

You supply two small TOML files; `run.jl` computes and writes HDF5 results;
`export.jl` reads those results and writes figures.

---

## 2. One-time setup

You need Julia installed. From the repo root (`d:\github\SCQ.jl`):

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

`--project=.` activates the `SCQ` package at the repo root (it ships a
`Project.toml` + `Manifest.toml`); `instantiate` downloads the exact dependency
versions. Do this once.

Verify the whole toolchain with the environment check, which runs every study's
bundled `example/` case at tiny Hilbert-space truncations:

```bash
julia --project=. -e 'using Pkg; Pkg.test("SCQ")'
```

If that passes, you are ready to run any study.

---

## 3. The case-directory model (the one thing to internalize)

A study is run against a **case directory**: a folder you own, kept *outside* the
repo, holding two fixed-name input files plus an `output/` subdir for results.

```
<case-dir>/
  device_config.toml   # the physical model  (a copy of a devices_config/ template)
  task_config.toml     # the simulation method + numerical truncations
  output/              # run.jl writes *.h5 here; export.jl writes plots/*.png
```

The filenames `device_config.toml` and `task_config.toml` are **fixed** -- the
entry looks for exactly those names. The split is deliberate:

- **Device config = physics.** Component parameters: transmon `Ec, Ej, ng`;
  resonator `omega, kappa_i`; coupling `g, X_eff`; drive `amplitude, omega_d`;
  etc. These describe the chip. Templates live in `devices_config/`.
- **Task config = method + convergence knobs.** Which device components to use
  (`[target]`), Hilbert-space truncations (`n_charge_cut`, `n_energy_cut`),
  sweep ranges, pulse shapes. Truncations are numerics, not physics, so they
  live here -- the same device can be reused across tasks with different cutoffs.

Two rules that catch people:

- Names under `[target]` in the task **must match** `[components.<name>]` /
  `[interactions.<name>]` / `[drives.<name>]` in the device file.
- Outputs always land in `<case-dir>/output/`, never wherever you launched from.
  Configs sit next to their outputs, so a case dir is a fully self-describing,
  reproducible record of a run.

For studies that sweep, reruns honor an **overwrite policy** in the task config
(`ask` / `skip` / `force`).

---

## 4. Your first run: the environment check (no arguments)

Run any study's entry with **no argument** and it uses that study's bundled
`example/` case directory -- a complete, copy-me sample. Try the simplest study:

```bash
julia studies/isolated_q/transmon_spectrum/run.jl   # no arg -> uses example/ case dir
```

`run.jl` prints something like:

```
transmon_spectrum: 11 points x 5 levels (ej_ec_ratio)
[done] -> .../studies/isolated_q/transmon_spectrum/example/output/plots/transmon_spectrum.png
```

The two `isolated_q` studies are small calculations, so they skip raw-data
saving and write figures straight to `example/output/plots/*.png` -- compute and
plot in one entry, no separate `export.jl`. Most other studies (Section 6) split
the two: `run.jl` writes `output/results.h5`, then `export.jl` reads it and
writes `output/plots/*.png`.

> Note: a fresh `julia run.jl` recompiles the whole stack (QuantumToolbox,
> CairoMakie) before a sub-second simulation runs, so the first call takes
> several seconds. Section 8 shows how to avoid paying that on every run.

---

## 5. A real run on your own case directory

To run on your own parameters, build a case directory and point the entry at it:

1. Make a folder anywhere outside the repo, e.g. `d:/cases/my_transmon/`.
2. Copy a current-format device template into it as `device_config.toml`:
   copy `devices_config/paper_q1.toml` -> `d:/cases/my_transmon/device_config.toml`.
   (This study reads only the `[components.qubit1]` block; the resonator /
   coupling / drive in the template are ignored. The study's own
   `studies/isolated_q/transmon_spectrum/example/device_config.toml` is a trimmed,
   guaranteed-matching alternative.)
3. Copy the study's example task into it as `task_config.toml`:
   copy `studies/isolated_q/transmon_spectrum/example/task_config.toml` ->
   `d:/cases/my_transmon/task_config.toml`.
4. Edit the numbers. Make sure `[target].active_component` (in the task) names a
   `[components.<name>]` that exists in your device file, and pick the `[sweep]`
   variable (`ng` or `ej_ec_ratio`).
5. Run it:

```bash
julia studies/isolated_q/transmon_spectrum/run.jl d:/cases/my_transmon
```

Figures appear in `d:/cases/my_transmon/output/plots/`. Use the same recipe for
any study -- only the study path and which templates you copy change (see the
catalog below). Studies that write `results.h5` also have an `export.jl` you run
afterwards (e.g. `coupled_qq/qq_coupling`).

---

## 6. The study catalog

All studies live under `studies/<category>/<study>/` and follow Section 5's
recipe. A *category* groups studies that need the same set of device parameters.

| Study (`studies/...`) | Computes | Task loader | Device template / required params |
|---|---|---|---|
| `isolated_q/duffing_to_transmon` | Fit `Ej/Ec(ng)` for a Duffing target; Duffing-vs-transmon spectra | `load_duffing_to_transmon_config` | Duffing oscillator `omega, alpha` |
| `isolated_q/transmon_spectrum` | Eigen-spectrum vs `ng` or `Ej/Ec` (+ Duffing overlay) | `load_transmon_spectrum_config` | qubit `Ec, Ej, ng` (`paper_q1.toml`) |
| `coupled_qr/qr_coupling` | Static dispersive spectrum, dressed-state labels | `load_qr_coupling_config` | qubit + resonator + coupling (`paper_q1.toml`) |
| `coupled_qq/qq_coupling` | Static QQ / ZZ coupling, cross-Kerr (chi) | `load_qq_coupling_config` | qubit1 + qubit2 + coupling (`two_transmon.toml`) |
| `coupled_network/switched_transfer` | Open-system network dynamics, step-switched couplings | `load_coupled_dynamics_config` | qubit+resonator graph (`three_transmon_resonator.toml`) |
| `driven_q/parametric_drive` | Parametric (flux-modulation) drive + sweep | `load_parametric_config` | flux-tunable qubit (+res+coupling) (`flux_transmon.toml`) |
| `driven_r/readout_pulse_shaping` | Shaped intracavity field (Square/TwoStep/ThreeStep) | `load_readout_config` | resonator + drive + waveguide (`paper_q1.toml`) |
| `driven_qr/mist` | **MIST two-phase pipeline:** Floquet basis + projection sweep | `load_mist_config` | qubit+resonator+coupling+drive+waveguide (`paper_q1.toml`) |

Two things to note:

- The two **`isolated_q`** studies are small calculations: they skip raw-data
  saving and write figures directly (no `results.h5`, no `export.jl`).
  `duffing_to_transmon` takes a Duffing-oscillator device (`omega, alpha`) and is
  a characterization helper -- it also reports the fitted `Ej, Ec` at the charge
  extremes (`ng = 0` and `ng = 0.5`).
- **`driven_qr/mist`** is a multi-stage pipeline with its own sweep and overwrite
  policy. Read `studies/driven_qr/mist/WORKFLOW.md` before running it; rich task
  examples are in `studies/driven_qr/mist/task_config_example/`.

---

## 7. Editing the task config: the knobs you will actually touch

Open the study's `example/task_config.toml` to see exactly what it accepts. The
transmon one is minimal:

```toml
[metadata]
experiment_name = "transmon_levels"

[target]
active_component = "qubit1"   # must match a [components.<name>] in the device file

[simParams.qubit1]            # Hilbert-space truncations (convergence knobs)
n_charge_cut = 30             # charge basis: -N .. +N
n_energy_cut = 12             # energy-basis truncation
```

What you typically change:

- **Truncations** (`n_charge_cut`, `n_energy_cut`): raise until results stop
  moving; lower for quick checks. They control accuracy, not physics.
- **Sweeps** (`[sweep]`, in studies that scan): `mode = "grid"` (Cartesian
  product of axes with `{ min, max, length }`) or `mode = "list"` (explicit
  points), plus `overwrite_policy = "ask" | "skip" | "force"`.
- **Pulse shape / timing** (readout and MIST): `shape = "Square" | "TwoStep" |
  "ThreeStep"` and a `[...timing]` block.
- **`[target]` names**: keep them in sync with the device file.

For a rich, fully-featured task config, read
`studies/driven_qr/mist/task_config_example/paper_q1_v2_example.toml` (Floquet
stage + pulse envelope + sweep). The device + task format is documented in
`devices_config/README.md`.

---

## 8. Fast iteration (skip per-run compile time)

A fresh `julia run.jl` JIT-compiles the whole stack before the simulation runs,
which dominates the wall time for small sims. To iterate, keep **one warm Julia
session** and call the study's `main(case)`:

```julia
julia> import Pkg; Pkg.activate("."); using SCQ
julia> include("studies/isolated_q/transmon_spectrum/run.jl")   # first call compiles (~8s)
julia> main("d:/cases/my_transmon")                    # edit task_config.toml; rerun = instant
```

TOML configs are re-read on every `main()` call, so tweaking parameters needs
nothing more. To hot-reload Julia **code** edits too, start
`julia -i dev/repl.jl` (loads Revise), then `includet(".../run.jl"); main(case)`.
For a single throwaway run, `julia -O0 --compile=min studies/.../run.jl <case>`
compiles fastest. (Full recipe: `CLAUDE.md` sec. 4.6.)

---

## 9. Inspecting outputs

- **Data:** `<case-dir>/output/*.h5` -- HDF5 with datasets plus scalar attributes
  (e.g. the `qq_coupling` run stores `delta`/`chi_perturb`/`zz_perturb` datasets
  and `g`/`omega2`/`alpha1`/`alpha2` attributes). The small `isolated_q` studies
  skip this and write figures only.
- **Figures:** `<case-dir>/output/plots/*.png`, written by `export.jl` (or by
  `run.jl` directly for the `isolated_q` studies).

To peek at raw data in a REPL:

```julia
using HDF5
h5open("d:/cases/qq_coupling/output/results.h5", "r") do f
    println(keys(f))            # datasets
    println(read(f["delta"]))   # a dataset
end
```

Because the configs live next to the outputs in the same case dir, any run is
fully reconstructable from its folder alone.

---

## 10. Gotchas

- **Run `Pkg.instantiate()` first.** Otherwise dependencies are missing.
- **Errors are explicit.** A missing config file or a missing required device
  parameter raises a clear, specific message (e.g. which `[components.*]` field
  is absent), not a bare `KeyError` -- read it; it usually names the fix.
- **No automatic 2pi.** TOML values are GHz/ns as written; any factor of 2pi is
  applied by the physics code, not at load time.
- **Filenames are fixed.** The two inputs must be named exactly
  `device_config.toml` and `task_config.toml`.
- **Use a current-format device template.** Templates must use the nested
  `[components.<name>]` + `physicsParams` schema (e.g. `paper_q1.toml`). An older
  flat `[transmon]`-style file will NOT load with the current loaders.
- **`duffing_to_transmon` needs a Duffing device** -- its `device_config.toml`
  holds a `DuffingOscillator` component with `omega, alpha` (not a transmon's
  `Ec, Ej`); the study fits the equivalent `Ej, Ec` itself.
- **No emoji** anywhere if you edit repo files (configs, code, notebooks) -- the
  repo enforces plain ASCII (`NOTE:`, `TODO:`, `WARNING:`).

---

## 11. Where to go next

- **Interactive exploration:** each study has a `.ipynb` notebook twin (same
  `using SCQ`) for poking at parameters and making publication figures.
- **The library API** (build your own simulations from `Transmon`, `Resonator`,
  solvers, ...): `CLAUDE.md` Module Summary (sec. 5) and `devices_config/README.md`.
- **The rules behind the layout** (library vs studies, the case-dir model,
  compute-vs-export split): `CONVENTIONS.md`.
- **The MIST pipeline** in depth: `studies/driven_qr/mist/WORKFLOW.md`.
