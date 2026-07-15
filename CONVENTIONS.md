# SCQ.jl Conventions

How code and simulations are organized in this repository. Read alongside
`.github/copilot-instructions.md` (project context) and
`studies/mist/WORKFLOW.md` (the MIST pipeline, the reference
implementation of these conventions).

These conventions govern the `studies/` layer. They are the target design;
some existing folders predate them and will be migrated incrementally.

---

## 1. Layering: library vs studies

Two layers, with a one-way dependency (`studies/` depends on `src/`, never the
reverse):

- **`src/` (the `SCQ` package) = reusable primitives.** Components, solvers
  (`Floquet`, `Semiclassical`), config parsing (`SimulationConfig`), storage
  helpers (`MISTStorage`). General, stable, and what another user builds on.
- **`studies/<study>/` = an assembled workflow + a thin entry.**
  The "powerful" pipeline that wires `src/` primitives into one specific
  simulation. Workflow code lives in the study, not in `src/`.

**Promotion rule (extract-on-reuse).** A study workflow is promoted into `src/`
only once it is mature AND needed by 2+ studies. Do not pre-abstract: start in
the study, lift to the library when a second study actually needs it.

---

## 2. What a "study" is

A **study = one entry + one task config + one device config.** The entry need
not be a notebook; a `.jl` script is preferred for reproducible/headless runs,
a notebook for interactive exploration. Both just `using SCQ`.

Each study **declares its required device-parameter set** -- its device-facing
interface (e.g. "needs qubit `Ec, Ej, ng`" vs "needs qubit + resonator +
coupling + drive"). It is defined by *which parameters a study extracts*, NOT
by which device file it runs against: a study uses only part of a device
config, so it can run against any device that supplies its set. Formerly this
set was a category directory level (`studies/<category>/<study>/`); it is now
documentation only -- a column in the `studies/README.md` index and a line in
each study's README. There is no category-level code.

### Study folder anatomy

```
studies/<study>/
├── run.jl          # entry: takes ONE path (a case directory); easy to call
├── workflow.jl     # compute pipeline, built from `using SCQ` (stable)
├── export.jl       # data/figure export -- the "parser" (volatile, see sec. 5)
├── README.md       # what it computes + required device-parameter set + knobs
├── <study>.ipynb   # OPTIONAL interactive twin of run/export
└── example/        # tracked sample case directory (env-check / template)
    ├── device_config.toml
    └── task_config.toml
```

The entry loads its workflow with a **local** `include("workflow.jl")` /
`include("export.jl")` -- never a `../` cross-tree include. A study folder is
therefore self-contained and can be copied as a starting template for a new
study or by another user.

---

## 3. The case directory (a run)

The entry takes exactly **one path**: a *case directory* with fixed-name inputs
and an `output/` subdir for results.

```
<case-dir>/                 # user-given, external, NOT committed to git
├── device_config.toml      # fixed name (a copy of a devices_config/ template)
├── task_config.toml        # fixed name
└── output/                 # all results written here
```

This single mechanism provides:

- **Provenance / reproducibility** -- the exact configs sit next to the outputs,
  so a run is fully reconstructable from its folder alone.
- **Real values stay out of git** -- the case directory is external and
  user-provided; nothing sensitive or churny is committed.
- **A runnable example for new users** -- the repo ships `example/`, a complete
  sample case directory; pointing the entry at it is the environment check.

Reruns honor the overwrite policy (`ask` / `skip` / `force`).

`devices_config/` remains the central **library of reusable device templates**.
Device files are *copied* into a case directory per run (a snapshot), which is
how reuse (Rule 2 below) and per-run provenance coexist.

---

## 4. Config rules

1. **One device + one task config per study.**
2. **The device config is a reusable building block.** A study extracts only the
   parameters it needs; that required-parameter set is declared in the study
   README and the `studies/README.md` index (sec. 2). The loader MUST validate
   a device against it and raise a clear,
   specific error when a required parameter is absent (e.g.
   `"study X requires [components.qubit1].Ej, missing in <device>"`),
   never a bare `KeyError`.
3. **Units:** GHz / ns throughout, no auto-conversion; energies use `E = hbar w`
   with `hbar = 1`. (See copilot-instructions sec. 4.1.)
4. **Examples are tracked, real configs are external.** Bundled `example/`
   configs live in the repo for the env check and as templates; real runs pass
   an external case-directory path.
5. **Outputs go to `<case-dir>/output/`**, declared by the case directory, not
   hardcoded in code.

---

## 5. Compute vs export are separate

Every study has two parts that talk only through files on disk:

- **`workflow.jl` (compute, stable)** -- runs the simulation, writes raw results
  (HDF5) into `<case-dir>/output/`.
- **`export.jl` (the "parser", volatile)** -- reads those results and produces
  figures / derived data. Export and figure formats change often; isolating this
  part means that churn never destabilizes compute or `src/`.

`studies/mist/run.jl` (compute) vs `export.jl` (export) -- and their
interactive twins `run_mist.ipynb` / `plot_mist.ipynb` -- are the reference
example of this split.

---

## 6. Environment check

`Pkg.test("SCQ")` runs each study's `example/` case directory at tiny
Hilbert-space truncations, so a new user verifies the toolchain with one command
and CI can do the same.

Each `run.jl` also exposes a `main(case)` function (behind a script guard) so a
study can be driven from a **warm REPL** to skip per-run compile latency: start
`julia -i dev/repl.jl`, then `includet(".../run.jl"); main(case)`. Tweaking TOML
configs needs no Revise (they are re-read each call); Revise only hot-reloads
Julia code edits. See copilot-instructions/CLAUDE.md sec. 4.6 for the full recipe.

---

## 7. Code style

- No emoji anywhere (source, notebooks, configs, commits). Use ASCII markers
  (`NOTE:`, `TODO:`, `WARNING:`, `# ---`).
- `Base.@kwdef struct` for parameter structs.
- Sparse matrices for Hamiltonians; dense `eigen` is fine for small truncations.
- Wrap final Hamiltonians/operators in `Qobj(...)`.
