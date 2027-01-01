# Changes

Versions follow `Project.toml`. While the major number is 0, a new minor number may change how things are used.

## Unreleased

- New study `readout_neighbours`: how much the phase of the other qubits turns and flips when one is read in the middle of a circuit,
  and which step at the ends of the readout pulse avoids it.
- New study `readout_limit`: how many photons a readout may use before it throws the qubit into higher levels, for a given pulse and at
  every offset charge.
- `SCQ.Readout`: a readout resonator with its Purcell filter, and SCQO's readout pulse, for every study that needs them.
- The web page shows a study that was added after it was last built. An update of a folder in place could leave new studies out.

## 0.4.0 (2026-12-30)

**Studies**

- New study `idle_points`: where the qubits and couplers of a chip should idle, from the frequencies, the drive crosstalk, the ZZ
  and the CZs to be made.
- New study `trotter_chain`: a chain source -> relay -> sink whose relay is emptied into its resonator after every step. What the
  reset leaves, and what then flows back into the source, follow from the tone, the resonator and the timing.
- `cz_gate` takes the flux lines as they are (`[lines]`: delay and tails): how well the delay must be right, how a gate changes
  after another one (`[after]`), and which pulse of the opposite sign behind the gate takes that away (`[scan]`, `[counter]`).
  `[gate] coupler_edge` gives the coupler an edge of its own. A task without these sections gives the numbers it gave before.
- `cz_gate` says what a benchmark of the gate should read (`[circuits]`): the error per Clifford in random circuits from T1, T2,
  slow noise, the memory of the flux lines, lost |11> and the single-qubit pulses, what removing each would save, and the
  virtual Zs that circuits want. `[scan]` then ranks counter pulses by that error, their time counted.
- `studies/cz_gate/lines_from_run.jl` turns a cryoscope run of SCQO into the `tails` of `[lines]`, behind the filter you name.

**Package**

- `open_case(dir; together = false)`: `[anchor]` moves every element in a model of its own, for a study that never models a whole
  chip at once.

**After updating**

- Run `julia --project=web -e "using Pkg; Pkg.instantiate()"` again before you start the web page. Nothing new is downloaded, but
  the page now also names `SparseArrays`, which `trotter_chain` uses.
- Twins, cases and results from 0.3.0 are read as before.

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
