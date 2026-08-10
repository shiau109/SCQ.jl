# Floquet hybridization study (`studies/floquet_hybridization`)

Driven-transmon Floquet spectrum + computational-state hybridization vs charge
drive amplitude -- the MIST study's Stage A (Floquet basis) plus a
hybridization observable, with NO time evolution (no sesolve / projection
sweep). Required device parameters: transmon qubit (`Ec`, `Ej`, `ng`) + drive
(`omega_d`) (former category `driven_q`).

## What it computes

For each `n_g` and each charge drive amplitude `zeta` on
`0 : charge_amp_step : charge_amp_max`, the Floquet modes of

```
H = 4 Ec (N - n_g)^2 - Ej cos(phi) + zeta N cos(omega_d t)
```

via the one-period propagator (`floquet_propagator`), tracked per reference.
Two representations of the same data:

1. **Quasienergy fan chart** -- tracked quasienergies of all modes vs `zeta`.
2. **Hybridization Theta** (arXiv:2501.09161, Eq. S30):
   `Theta_c = 1 - |<c|psi_best>|^2`, where `|c>` is the reference
   computational state and `|psi_best>` the Floquet mode with maximum overlap
   with it. `Theta_0` measures hybridization of `|0>` with everything else,
   `Theta_1` of `|1>` -- two lines per figure, black/red like FIG. S9(a) of
   arXiv:2501.09161. Away from resonance `Theta ~ 0`; on a multi-excitation
   resonance the mode is an equal superposition and `Theta -> 1/2`.

This is the fixed-drive-frequency 1D cut of the paper's FIG. S9 map; sweeping
`omega_d` (the `omega/omega_q` axis) is the planned next step.

Reference (`floquet.reference`, both allowed at once):

- `"bare"` -- `|c>` is the fixed amp = 0 mode mapped to the bare transmon
  state. Paper-like, but without the AC-Stark polynomial-fit correction
  (arXiv:2501.09161 Eq. S38): at strong drive the smooth Stark background
  contributes to Theta on top of the resonance features.
- `"adiabatic"` -- `|c>` is the previous amp step's tracked mode
  (step-to-step diabaticity): resonances appear as narrow spikes on a ~0
  background; spike magnitude depends on `charge_amp_step`.

## Layout

```
floquet_hybridization/
|-- run.jl          # compute entry  (case dir -> output/results.h5)
|-- export.jl       # export entry   (results.h5 -> output/plots/*.png)
|-- workflow.jl     # module FloquetHybridizationStudy, built on `using SCQ`
|-- README.md
`-- example/        # bundled env-check case dir (coarse, NOT converged)
    |-- device_config.toml
    `-- task_config.toml
```

## Run

```bash
# environment check -- runs the tiny bundled example/
julia studies/floquet_hybridization/run.jl
julia studies/floquet_hybridization/export.jl

# a real run -- point at an external case directory (kept out of git)
julia -t auto studies/floquet_hybridization/run.jl  /path/to/my_case
julia         studies/floquet_hybridization/export.jl /path/to/my_case
```

`run.jl` threads the per-amp Floquet eigensolves (the expensive, embarrassingly
parallel part; the mode tracking that follows is serial but cheap). Threads are
opt-in, so pass `-t auto` -- without it Julia runs single-threaded. The run
prints its thread count so a silent fallback is visible.

## Task config knobs

See `example/task_config.toml` and the `load_floquet_hybridization_config`
docstring. Non-obvious keys:

- `floquet.charge_amp_max` (GHz) -- the amp-grid stop; unlike mist, the grid
  is specified directly (no derivation from a resonator transmission amp).
- `floquet.method` -- only `"propagator"` is supported by the workflow.
- `[sweep]` carries up to two axes, swept as a Cartesian grid. Each accepts a
  scalar, an array, or a `{min, max, length}` table:
  - `n_g` -- gate charges; defaults to the device qubit's `ng`.
  - `ej_ec_ratio` -- `Ej = ratio * Ec` with `Ec` held fixed (`Ec` is set by the
    shunt capacitance and is not an experimental knob, whereas `Ej` is set by
    the junction). Defaults to the device's own `Ej/Ec`.

### Sweeping `ej_ec_ratio`: two things to watch

`omega_q = sqrt(8 Ej Ec) - Ec` grows with the ratio while `omega_d` is fixed,
so the sweep scans the drive *toward* the qubit. Consequences:

1. **The Eq. S37 power axis breaks down at high ratio.** Its denominator is
   `(omega_d^2 - omega_q^2)^2`, which vanishes when the drive reaches the
   qubit, so `delta_omega_ratio` diverges there. The 2D maps therefore use the
   raw drive amplitude `zeta`, not `delta_omega/omega_q`. The workflow warns
   for points within 5% of `omega_q`.
2. **`n_energy_cut` must cover the well at the LARGEST ratio.** Bound levels
   number about `sqrt(8*ratio) - 1` -- ~12 at ratio 20 but ~24 at ratio 80 --
   and the resonances of interest terminate near the top of the well. The
   workflow warns when the configured cut falls short, because otherwise the
   physics simply goes missing with no other symptom.

## Output (`output/results.h5`)

- attrs: `omega_d`, `omega_q` (Duffing approx), `references`, `n_ng`
- `amp_grid` (n_amp): `zeta` values (GHz)
- `delta_omega_ratio` (n_amp): AC-Stark ratio `delta_omega/omega_q` per amp
  (arXiv:2501.09161 Eq. S37) -- FIG. S9's power axis, for later comparison
- `n_g_axis`, `ej_ec_ratio_axis` : the two swept axes
- `point_NNNN/` per `(n_g, ej_ec_ratio)` point: attrs `n_g`, `ej_ec_ratio`,
  `Ej`, `omega_q`, `omega_d_over_omega_q`, `ng_idx`, `ratio_idx`; datasets
  `delta_omega_ratio` (per amp; `omega_q` depends on `Ej`, so this is
  per-point), `mapping` (bare -> Floquet index at amp = 0), and
  `quasienergies_<ref>` / `hybridization_<ref>`, each `(n_amp, n_modes)` with
  columns ordered by bare state (column 1 = `|0>`, column 2 = `|1>`, ...).

Figures in `output/plots/` depend on the `ej_ec_ratio` axis length:

- **length 1** -- line figures per `(n_g, reference)`: `floquet_spectrum_*`
  (fan chart), `hybridization_*` (Theta vs zeta) and `hybridization_stark_*`
  (Theta vs `delta_omega/omega_q`).
- **length > 1** -- `map_theta_state<0|1>_*`: Theta over `(Ej/Ec, zeta)` on a
  log colour scale, with a second `omega_d/omega_q` axis and FIG. S9's
  1.2-1.8 window marked. This is the FIG. S9 format.

## Interpreting the result

The primary criterion is the paper's own (Eq. S30): on resonance the Floquet
mode becomes an equal superposition of the computational and non-computational
state, so `Theta -> 1/2`. Off resonance `Theta` sits at a small baseline
(~1e-5 with the adiabatic reference). `Theta = 1/2` is a hard ceiling for
two-state mixing, and observing peaks that approach but never cross it is
itself strong evidence the tracking is sound.

The quasienergy fan chart is a secondary cross-check: a genuine resonance
should also show an avoided crossing (a gap minimum, folded modulo `omega_d`)
at the same amplitude. **This cross-check degrades as the mode count grows.**
With `n_energy_cut = 35` the mean quasienergy spacing inside the folding
window is only ~`omega_d/35`, so accidental near-degeneracies with unrelated
modes are common and a naive "smallest gap to any mode" test misattributes the
partner. Compare gaps to a *fixed* partner mode across the window, and treat a
failed gap test at high mode count as inconclusive rather than as evidence
against a resonance whose `Theta` reaches ~1/2.
