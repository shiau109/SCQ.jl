# parametric_2Q1C

Parametric excitation transfer between two data qubits (q1, q2) through a
frequency-modulated tunable coupler (c). All three elements are 3-level
Duffing oscillators; the coupler frequency is modulated around its parking
point to activate a sideband that swaps |100> and |010> (tensor order
q1, q2, coupler). The study tracks the population of EVERY basis state
|n_q1 n_q2 n_c> as a function of evolution time and, optionally, of the
driving (modulation) frequency or amplitude via a 1-D sweep.

Required device parameters: three `DuffingOscillator` components (`omega`,
`alpha`; optional `gamma`; the coupler also `Ec`, `Ej` for flux mode) + three
`exchange_coupling` interactions carrying `physicsParams.g_const`.
See `../../CONVENTIONS.md`.

## Physics

```
H(t)/2pi = sum_j [ omega_j n_j + (alpha_j/2) a_j' a_j' a_j a_j ]
         + g12 X12 + g1c(t) X1c + g2c(t) X2c        X_ab = a'b + ab'  (RWA)
g_ab(t)  = g_const * sqrt(omega_a * omega_b(t))     (GHz)
```

Coupler modulation, `[modulation].mode`:

- `"ideal"` (default): `omega_c(t) = omega_c0 + A_m cos(2pi omega_m t + phi)`.
- `"flux"`: flux pulse -> `Ej_eff` (with SQUID asymmetry `d`) ->
  `transmon_approx`, i.e. the physical |cos| flux nonlinearity; needs coupler
  `Ec`, `Ej` in the device file. Precomputed over the time grid and linearly
  interpolated.

The q1-c and q2-c couplings breathe with `omega_c(t)` through the sqrt factor;
the direct q1-q2 coupling is static. Decay: `c_ops = sqrt(2pi gamma_j) a_j`
per element with positive `gamma`; when all `gamma` are zero the study runs
`sesolve`, otherwise `mesolve`.

UNITS: the TOML stores plain GHz / ns; the workflow applies the single factor
of 2pi in code (unlike `switched_transfer` / `parametric_drive`, whose TOMLs
are pre-multiplied angular rad/ns).

- `run.jl` / `export.jl` -- case-dir compute / figures
- `workflow.jl` -- `build_2q1c_system`, `make_omega_c_of_t`,
  `run_parametric_2q1c` (module `Parametric2Q1CStudy`)
- `example/` -- env-check case dir (device_config.toml + task_config.toml)

```bash
julia studies/parametric_2Q1C/run.jl
julia studies/parametric_2Q1C/export.jl
```
No argument runs the bundled `example/`; pass an external case directory for
real runs.

## Config knobs (task_config.toml)

- `[target]` -- names of the three components and three couplings
  (qubit1_name, qubit2_name, coupler_name, coupling_q1c, coupling_q2c,
  coupling_q1q2).
- `[simParams.<name>].dim` -- per-element truncation (default 3).
- `[modulation]` -- `mode`; ideal: `A_m`, `omega_m` (GHz), `phi` (rad);
  flux: `DC_flux`, `A_flux` (Phi/Phi_0), `omega_flux` (GHz), `phi_flux`, `d`.
- `[initial].levels` -- Fock levels `[n_q1, n_q2, n_c]`, default `[1, 0, 0]`.
- `[time]` -- `t_end`, `dt` (ns).
- `[sweep]` (optional) -- `param` = `"omega_m"` or `"A_m"` (ideal mode) or
  `"omega_flux"` (flux mode), `start`, `stop`, `num_points`. Absent -> single run.

The bundled example modulates at `omega_m = 0.0976` GHz: the bare q1-q2
splitting is 0.101 GHz, and the coupler Lamb shifts (q1 +14.2 MHz,
q2 +10.8 MHz) pull the dressed sideband down to about 0.0976. This estimate is
second-order perturbative (g/Delta ~ 0.22); sweep `omega_m` over 0.090-0.106
to pin the true resonance.

## Outputs

- `<case>/output/results.h5` -- `tlist`, `labels`; single run: `populations`
  (n_states x n_times); sweep: `all_populations` (n_states x n_times x n_sweep)
  + `sweep_vals`; attrs `mode`, `sweep_param`, element names, `dims`.
- `<case>/output/plots/` (written by `export.jl`):
  - single: `key_states.png` (P(000), P(100), P(010), P(001) + leakage vs
    time), `all_states_heatmap.png` (all basis states vs time).
  - sweep: `sweep_heatmaps.png` (P(010) and P(100) over time x sweep axis),
    `final_vs_sweep.png` (final-time key-state populations vs sweep value).
