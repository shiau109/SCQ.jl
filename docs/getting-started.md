# Getting started

All commands run from the repository root. Frequencies are cyclic GHz, times ns, flux in flux quanta
(Phi0), bias in V.

## Install

```powershell
julia --project=. -e "using Pkg; Pkg.instantiate()"
```

## Ask a question

A question has four parts: a device, what you want to know, an operating point, and a model.

```julia
using SCQ

d    = device(open_twin("devices/paper_q1"))
spec = ModelSpec(q1 = Charge(30, 12), r1 = Fock(6))

predict(d, :f01, :q1, OpPoint(), spec)                       # dressed by the resonator
predict(d, :chi, [:q1, :r1], OpPoint(), spec)                # (f_r(0) - f_r(1)) / 2
predict(d, :f01, :q1, OpPoint(q1 = (ng = 0.5,)), ModelSpec(q1 = Charge(30, 12)))   # the bare transmon
```

Only the elements in the model exist for that question. `?predict` lists the observables. To ask
several questions at one point, solve once: `sp = diagonalize(assemble(d, OpPoint(), spec))`, then
`predict(sp, :f01, :q1)`.

You know f01 and the anharmonicity and want Ec and Ej: `transmon_from(4.912, -0.215)`.

## Describe a device

A twin is a directory with a `design.toml`:

```toml
[chip]
name = "demo"

[elements.q1]
type        = "tunable_transmon"
Ec          = { value = 0.20, sigma = 0.01 }      # sigma: how well you know it
Ej_max      = { value = 18.0, sigma = 1.5 }
d           = 0.0                                 # no sigma: an assumption, held fixed
flux_offset = { value = 0.0, sigma = 0.1 }
ng          = { range = [0.0, 0.5] }              # unknown within a range

[controls.q1_z]
type = "flux_line"
M    = { q1 = { value = 1.2, sigma = 0.4 } }      # Phi0 per volt
```

What each element type takes is in the design document, sec. 6. A parameter you leave out is unknown,
and a calculation that needs it says so.

## Evolve in time

```julia
d  = device(open_twin("devices/star_3q1r"))
op = OpPoint(q1 = (flux = flux_for(d, OpPoint(), :q1, 4.0),), qe = (flux = flux_for(d, OpPoint(), :qe, 5.0),))
s  = step!(Schedule(), :q1, 0, 12.5, flux_for(d, op, :q1, 5.0))      # tune q1 onto qe for 12.5 ns
t  = 0:0.1:20
m  = time_model(d, op, ModelSpec(q1 = TwoLevel(), qe = TwoLevel()), s, t; dissipation = true)
r  = evolve(m, Dict(:q1 => 1), t; observables = number_operators(m.sys))
r.expect                                                             # element x time
```

## Run a study

```powershell
julia -t auto studies/transfer/run.jl studies/transfer/example_steps
julia studies/transfer/export.jl studies/transfer/example_steps
```

With no argument a study runs its bundled example. For your own run, copy the example's `task.toml` to
a new directory outside this repository, change `[twin] path`, and pass that directory. Results and
figures appear in its `output/`. The same from a browser, with a record of every run: `web/README.md`.
`studies/README.md` lists the studies; `CONVENTIONS.md` explains the
task file.

Starting Julia takes most of a short run. `julia -i dev/repl.jl` opens a session that stays warm:
`include("studies/transfer/run.jl")`, then `main("path/to/case")` as often as you like.

## Calibrate on measurements

```julia
tw  = open_twin("path/to/twin")                        # with a scqo.toml that translates the names
imp = read_run(tw, "<SCQO run folder>"; sigma = Dict("f01" => 2e-5))   # prints; writes nothing
import_records!(tw, imp)

cal = calibrate(tw; free = ["q1.Ec", "q1.Ej_max", "q1.flux_offset", "q1_z.M.q1"],
                spec = ModelSpec(q1 = Charge(15, 4)), nuisance = Dict("q1.ng" => Profile(3)),
                records = records(tw; observable = "f01", target = "q1"))
cal                                                    # read this before going on
commit!(tw, cal; notes = "why this version")
```

In the report, look at:

- **reduced chi2**: far above 1 means the model does not describe the data, and the sigmas are too small;
- **identifiability**: a direction below 1 is set by your prior, not by the data;
- **another solution**: a different set of parameters fits about as well;
- **starting points**: when only one reached the solution, try a larger `nstart`.

Fit parameters that dress each other together, for example a qubit, its resonator and their
coupling. A staged plan (`run_plan`) selects their records with `elements = ["q1", "r1"]`.

A pair with its coupler is a stage without the resonators. There the qubits' `Ej_max` also takes up the
resonators' shift, so it belongs to that stage only:

```toml
[[stage]]
name    = "c23"
free    = ["q2.Ej_max", "q3.Ej_max", "c23.Ej_max", "c23.flux_offset", "c23_z.M.c23", "q2_c23.g", "q3_c23.g", "q2_q3.g"]
locals  = ["q2.Ej_max", "q3.Ej_max"]                  # fitted here, not written into the version
spec    = { q2 = "Charge(12,4)", q3 = "Charge(12,3)", c23 = "Charge(12,3)" }
records = { file = "20261228-081329" }                 # the runs, by the start of their names
```

## Ask about today's chip

A chip drifts between calibrations. `anchor` moves the device to the f01 measured now, for one question:

```julia
dev, changes = anchor(d, op, spec, Dict(:q2 => 5.18261, :q3 => 4.674851); by = Dict(:q3 => :flux_offset))
```

`changes` says how far each parameter went, to be compared with its `sigma`. For the uncertainty of an
answer, ask it of `sample_devices(tw, version, 48)` as well.
Start Julia with threads (`julia -t 4`) when the model has several elements.

Sections 8 and 9 of the design document say what is done and why.
