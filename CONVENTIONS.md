# Conventions for studies

`src/` holds what every question needs. `studies/` holds the questions. A study uses the package and
the package never uses a study.

## A study

```
studies/<study>/
  workflow.jl    a module with read_case(dir): reads and checks the case, computes nothing long;
                 and run_case(dir): calls read_case, computes, writes the results
  run.jl         the entry: julia run.jl [<case-dir>]
  export.jl      the figures: julia export.jl [<case-dir>]; reads results only, computes nothing
  example/       a small case that runs in seconds (example_<x>/ when there are several)
  README.md      what it answers, its task sections, its output
  study.toml     how the web page names it: module, title, question, needs; and `measured`, the
                 task sections besides [anchor] that hold values measured on the device of the task
```

The web page loads every `workflow.jl`: a package that one uses must stand in `web/Project.toml` too.
`Pkg.test()` does not see it when it is missing; the tests of `web/` do.

A study parses no device. It opens a twin, states a model and an operating point, and calls
`assemble`, `predict`, `evolve` and the other functions of the package.

`read_case` finds every mistake that can be found without computing, because the web page calls it before a
simulation starts. Element names go through `task_element`, which checks them against `[model]`.

**When to move code into `src/`:** when a second study needs it. Until then it stays in the study.

**When to add a study:** when the question is new. A new schedule, sweep or device is a new case of
an existing study.

## A case

A case is a directory with a `task.toml`; results go to `output/` beside it. Keep real cases outside
this repository. The first four sections are the same in every study:

```toml
[twin]
path    = "D:/project/scq_knowledge/scq-reports/reports/crossv1/twin"   # or relative to the case
version = "v0001"        # optional; default: the twin's HEAD. "design" for the design values

[model]                  # how each element is modelled; an element left out is not modelled
q4 = "Charge(15, 5)"     # Charge(ncut, nlevels) | Duffing(nlevels) | TwoLevel()
r4 = "Fock(6)"

[at]                     # optional; the operating point
q4_z = 0.012             # a flux line (V)
q4   = { ng = 0.25 }     # or an element directly: flux (Phi0), ng

[anchor]                 # optional; the f01 measured at [at] (GHz), in the model above
q4 = 4.6123              # moves Ej_max; or { f01 = 4.6123, by = "flux_offset" }
```

`open_case` gives the study the device already moved onto `[anchor]`. The results still name the version of the
twin, which has not changed; the `task.toml` beside them says where it was moved.

The study adds its own sections and reads them with `section` / `table_array`, which reject unknown
keys. A sweep axis is a number, a list, or `{ min, max, length }` (`axis`). Write the version into a
task whose results will be quoted, so that a later calibration does not change them.

A result must not depend on anything outside the case and the twin version.

## Results

`write_result` stores every array with its unit, and the twin path, version, twin hash and model as
file attributes. A study with large intermediate files (`mist`) also stores a `params_hash` of
everything the file depends on, and uses `plan_writes` to decide what to reuse or overwrite.

Frequencies are cyclic GHz and times ns, also in files.

## Tests

`test/test_studies.jl` runs every study on a reduced example and checks a number that a wrong unit or
frame would change. A new study adds itself there.
