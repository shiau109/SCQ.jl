# SCQ.jl

Julia simulation toolkit for transmon qubits and circuit QED: MIST semiclassical qubit–resonator
dynamics, Floquet analysis of driven transmons, and transmon characterization. Config-driven via
TOML (device + task configs), driven by `run.jl` scripts for reproducible/headless
runs or Jupyter notebooks for interactive exploration.

See [CLAUDE.md](CLAUDE.md) for the full architecture, conventions, and module reference.

New here? [docs/getting-started.md](docs/getting-started.md) is a step-by-step
operator walkthrough: setup -> first run -> your own case directory -> the full
study catalog.

## Running a study

Each study under `studies/<study>/` is driven by a **case directory**
that holds two fixed-name configs and receives all outputs. The study index
(what each computes, which device parameters it needs) is
[studies/README.md](studies/README.md).

```
<case-dir>/
  device_config.toml   # the physical model (copy a devices_config/ template)
  task_config.toml     # the simulation method
  output/              # results land here
```

Compute, then make figures:

```bash
julia studies/qq_coupling/run.jl    <case-dir>   # -> <case-dir>/output/*.h5
julia studies/qq_coupling/export.jl <case-dir>   # figures from output/
```

With no argument, `run.jl` runs the bundled `example/` case directory (the
environment check / a copy-me template). `Pkg.test("SCQ")` runs every study's
`example/` at tiny truncations.

## Fast iteration (skip per-run compile time)

A fresh `julia run.jl` recompiles the whole stack before a sub-second sim, so for
parameter scans or debugging keep ONE warm session and call the study's
`main(case)` (each `run.jl` exposes it; running as a script still works):

```julia
julia> import Pkg; Pkg.activate("."); using SCQ
julia> include("studies/qq_coupling/run.jl")   # first call compiles (~8s)
julia> main("path/to/case")     # edit task_config.toml; rerun = milliseconds
```

Editing TOML configs needs nothing more -- they are re-read on every `main()`
call. To hot-reload Julia *code* edits too, use `julia -i dev/repl.jl` (loads
Revise), then `includet(".../run.jl"); main(case)`. See [CLAUDE.md](CLAUDE.md)
sec. 4.6 for the full recipe (including the `-O0 --compile=min` one-shot trick).
