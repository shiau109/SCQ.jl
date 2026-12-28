# SCQ.jl

Simulation of superconducting circuits (transmons, resonators, tunable couplers) in Julia, built
around a **digital twin** of the chip: one description of the device, entered as a design or
calibrated on measurements, answers every question. Read `docs/design/digital_twin.md` before
changing anything in `src/`; it is the authority on concepts, units and conventions.

Cross-repo terms (experiment, probe, estimator, model) are SCQO's. SCQ.jl is the **model** side. It
exchanges files with the Python repos and never calls them.

## Layout

| path | what |
|---|---|
| `src/` | the package, one module per file; `src/SCQ.jl` shows the dependency order. `using SCQ` exports all of it |
| `studies/` | questions put to a twin; see `CONVENTIONS.md` and `studies/README.md` |
| `devices/` | example twins for the bundled study cases |
| `web/` | the web page that runs studies and keeps their results: a package of its own (`web/README.md`) |
| `test/` | `Pkg.test()`, about 5 minutes; `reference.jl` holds independent formulas |
| `docs/` | `design/digital_twin.md` (the design), `getting-started.md` (how to run things) |
| `tmp/` | old scratch files. Ignore: do not read, change or cite them |

The twin of a real chip is data, not code: it lives in `scq-reports/reports/<chip>/twin/`.

## Rules that are easy to break

- **Cyclic GHz, ns, Phi0, V.** The factor 2 pi enters only where a Hamiltonian or a rate equation
  is built (`Models.assemble`, `Floquet`, `Fields`, `Dynamics`). Never store or pass an angular
  frequency. Files from before 2026-12-13 hold angular values under the name GHz.
- **One forward model.** Anything that predicts a measurable quantity goes through
  `assemble` / `predict`. Do not write `sqrt(8 Ec Ej) - Ec` next to it.
- **The coupling `g` multiplies `Q_A Q_B`**; the exchange rate `g01` is derived and moves with flux.
- **Unknown is not zero.** A missing parameter is an error that names it. An `Interval` is never
  replaced by its middle.
- **No silent defaults in files.** Every reader rejects keys it does not know.
- **Versions and records of a twin are never edited.** Calibrate again instead.
- **A fit of a pair leaves its qubits alone.** Modelled without the resonators, the `Ej_max` that
  fits is not the qubit's: list it under `locals`, and `anchor` the device when that model is used.
- A dressed state has a name only when its overlap is at least 0.6; near a crossing the query
  throws `AmbiguousLabel`. Catch that error, do not lower the threshold to get a number.

## Style

- No emoji anywhere. Plain ASCII in source files and tasks.
- A docstring says what a thing is and in which units; a comment says why, not what.
- A new module or a changed number needs a test against something independent: a closed form, a
  symmetry, or `test/reference.jl`.

## Running

```powershell
julia --project=. -e 'using Pkg; Pkg.test()'
julia -t auto studies/mist/run.jl <case-dir>
```

Tests of the web page are separate; `web/README.md` has the commands. `dev/repl.jl` keeps a warm session. Adding a dependency: `julia --project=. -e 'using Pkg; Pkg.add("X")'`.
