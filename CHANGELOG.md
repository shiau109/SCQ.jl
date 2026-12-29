# Changes

Versions follow `Project.toml`. While the major number is 0, a new minor number may change how things are used.

## Unreleased

- `cz_gate` takes the flux lines as they are (`[lines]`: delay and tails): how well the delay must be right, how a gate changes
  after another one (`[after]`), and which pulse of the opposite sign behind the gate takes that away (`[scan]`, `[counter]`).
  `[gate] coupler_edge` gives the coupler an edge of its own. A task without these sections gives the numbers it gave before.

## 0.3.0 (2026-12-28)

**A web page** (`web/README.md`), a package of its own beside SCQ.jl:

- run any study from a form or its task file, checked before it starts, and keep every simulation with its settings,
  parameters, code version, log and results;
- take the latest standing biases and frequencies of a chip from SCQO, use only those that still apply where the chip
  stands now, run an earlier simulation again with them, and compare the two (needs SCQO 7.6.0 or later);
- see how well a twin describes its measurements, and move biases and parameters with the measurements drawn in.

**Package**

- `compare_records` says for every record whether a version of a twin describes it. `linear_spread` gives the
  uncertainty of a prediction. The scatter of a frequency over `sample_devices` is far larger than its uncertainty.
- `[anchor]`, the f01 measured today, works in every study, not only in `cz_gate`.
- New study `bias_sweep`: any observable against a flux bias or ng.
- Versions of a twin list the record files of each fit.

**After updating**

- Run `julia --project=. -e "using Pkg; Pkg.instantiate()"` again: the repository is now a workspace of two packages.
- A study of your own needs a `read_case` and a `study.toml` to appear on the page (`CONVENTIONS.md`).
- A `[model]` that names an element the device does not have is now an error.
- Twins and results from 0.2.0 are read as before.

## 0.2.0 (December 2026, not tagged)

SCQ.jl rebuilt around a digital twin of the chip: one description of the device, entered as a design or calibrated on
measured runs, answers every question (`docs/design/digital_twin.md`). Frequencies are cyclic GHz everywhere. Later in
this version: the CZ study, staged calibration with `locals`, `anchor` and `sample_devices`, and voltages taken as a
run states them.
