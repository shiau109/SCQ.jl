# Studies index

A study is a self-contained simulation workflow assembled from the `SCQ`
package: `run.jl` (case-dir compute -> `output/results.h5`), `export.jl`
(figures from `output/`), `workflow.jl` (the compute module, built on
`using SCQ`), `example/` (bundled env-check case dir with `device_config.toml`
+ `task_config.toml`), and a `README.md` stating what it computes and which
device parameters it requires. A `.ipynb` notebook is an optional interactive
twin. The governing rules are in `../CONVENTIONS.md`; a step-by-step operator
walkthrough is in `../docs/getting-started.md`.

## Running

```bash
julia studies/<study>/run.jl    [<case-dir>]   # compute -> <case>/output/results.h5
julia studies/<study>/export.jl [<case-dir>]   # figures -> <case>/output/plots/
```

With no argument both use the study's bundled `example/`. Units are GHz / ns
throughout (hbar = 1, no automatic 2pi).

Studies were formerly grouped in category directories by their required
device-parameter set; that set is now the third column below and a line in each
study's README. Reusable device templates live in `../devices_config/`.

## Index

| Study | What it computes | Required device parameters (former category) | Config loader | Entry |
|---|---|---|---|---|
| `duffing_to_transmon` | Fits exact-transmon (Ej, Ec) reproducing a Duffing target (omega, alpha) across ng in [0, 0.5]; Duffing-vs-exact spectra + deviation | Duffing oscillator omega, alpha (`isolated_q`) | `load_duffing_to_transmon_config` | `run.jl` / `export.jl` |
| `transmon_spectrum` | Exact transmon eigen-spectrum vs ng or Ej/Ec ratio, with Duffing overlay | transmon Ec, Ej, ng (`isolated_q`) | `load_transmon_spectrum_config` | `run.jl` / `export.jl` |
| `qr_coupling` | Static dispersive spectrum; dressed vs bare energies with dominant-bare-state labeling | qubit + resonator + coupling, undriven (`coupled_qr`) | `load_qr_coupling_config` | `run.jl` / `export.jl`, notebook |
| `qq_coupling` | Static cross-Kerr (chi) and ZZ shift vs qubit-qubit detuning, perturbative vs numerical | two qubits + exchange coupling, undriven (`coupled_qq`) | `load_qq_coupling_config` | `run.jl` / `export.jl`, notebook |
| `switched_transfer` | Open-system excitation transfer through a qubit/resonator graph with step-switched exchange couplings | qubit/resonator network + couplings + decay (`coupled_network`) | `load_coupled_dynamics_config` | `run.jl` / `export.jl`, notebook |
| `tuned_transfer` | Open-system excitation transfer through a fixed-coupling graph by tuning qubit eigenfrequencies over time (step gating or sine parametric modulation); inverse of `switched_transfer` | qubit/resonator network + constant couplings + decay, detuned idle freqs (`coupled_network`) | `load_tuned_dynamics_config` | `run.jl` / `export.jl` |
| `parametric_drive` | Flux-modulated (parametric) qubit-resonator dynamics; single run or sweep (array / full / effective modes) | flux-driven qubit + resonator + coupling (`driven_q`) | `load_parametric_config` | `run.jl` / `export.jl`, notebook |
| `parametric_2Q1C` | Parametric excitation transfer between two data qubits via a frequency-modulated tunable coupler; all basis-state populations, single run or sweep over omega_m / A_m / omega_flux | two Duffing qubits + Duffing coupler + three exchange couplings with g_const | `load_parametric_2q1c_config` | `run.jl` / `export.jl` |
| `readout_pulse_shaping` | Analytic shaped intracavity readout field (Square / TwoStep / ThreeStep) with amplitude + phase correction | driven resonator + waveguide + readout drive (`driven_r`) | `load_readout_config` | `run.jl` / `export.jl`, notebook |
| `mist` | Two-phase MIST pipeline: Floquet basis (Stage A) + projection sweep (Stage B); own storage tree and overwrite policy | qubit + resonator + coupling + drive + waveguide (`driven_qr`) | `load_mist_config` | `run.jl` / `export.jl`, `run_mist.ipynb` / `plot_mist.ipynb`; see `WORKFLOW.md` |
| `floquet_hybridization` | Driven-transmon Floquet quasienergy spectrum + hybridization Theta = 1 - \|<c\|psi>\|^2 of \|0> and \|1> vs charge drive amp (arXiv:2501.09161 Eq. S30), swept over n_g and/or Ej/Ec; 2D Theta maps in the FIG. S9 format. No time evolution (mist Stage A only) | transmon Ec, Ej, ng + drive omega_d (`driven_q`) | `load_floquet_hybridization_config` | `run.jl` / `export.jl` |

`mist` is the reference study for the conventions (compute/export notebook
twins, `WORKFLOW.md` pipeline spec, `task_config_example/` template TOMLs).
