# tuned_transfer

Open-system dynamics of a small qubit+resonator network with **constant
(always-on) exchange couplings** and **time-dependent qubit eigenfrequencies** --
the inverse of `switched_transfer` (constant frequencies + switched couplings).
With the coupling always on, tuning two coupled qubits into resonance drives a
vacuum-Rabi swap, while detuned (parked) qubits stay frozen. Prepare a qubit in
|e>, vary the qubit frequencies over time, and watch the excitation move through
the graph.

Example device: three 2-level qubits + one resonator, star-coupled at the hub qe
(q1-qe, qe-q3, qe-re), with **mutually detuned idle frequencies**. The bundled
task (step mode) tunes each spoke onto the fixed hub for one full swap window
(pi/(2g) = 12.5 ns), transferring the excitation q1 -> qe -> q3; `export.jl` plots
element populations (top) and the qubit frequency trajectories (bottom).

Required device parameters (a qubit+resonator graph with **detuned** idle
frequencies + constant couplings + decay, former category `coupled_network`):
qubits (`omega`, `gamma`), one resonator (`omega`, `kappa_i`), and exchange
couplings (`g`) among them. See `../../CONVENTIONS.md`.

- `run.jl` / `export.jl` -- case-dir compute / figures
- `workflow.jl` -- `build_tuned_system`, `run_tuned_transfer`
  (module `TunedTransferStudy`); a generic device-graph builder that assembles
  `H(t)` (static couplings + per-qubit frequency deviations), `psi0`, `c_ops`, `e_ops`
- `example/` -- env-check case dir (device_config.toml + task_config.toml)

## Two frequency modes (`[frequency].mode`)

**`step`** (bundled example) -- piecewise-constant `omega_i(t)`: each
`[[frequency.step]]` entry `(qubit, t_on, t_off, omega)` steps that qubit to
`omega` during `[t_on, t_off)`, else its device idle frequency. The faithful
inverse of switched_transfer's box couplings; transfer is gated by tuning into
resonance. Windows for the same qubit must not overlap.

**`sine`** -- continuous `omega_i(t) = omega_i0 + A cos(omega_m t + phi)` per
`[[frequency.sine]]` entry `(qubit, A, omega_m, phi)` (`phi` optional). A
parametric (sideband) swap opens when `omega_m` matches a qubit-qubit detuning;
the effective coupling is `g_eff = g J_1(A/omega_m)`. Paste-in alternative task
(same device):

```toml
[time]
t_end = 60.0
dt    = 0.05

[frequency]
mode = "sine"

# Parametric q1 <-> qe swap: omega_m = |Delta_q1,qe| = 2*pi*1.0; A/omega_m ~ 1.8
# sits near the J_1 maximum -> g_eff = g*J_1(1.8) = 0.0731, t_swap ~ 21.5 ns.
[[frequency.sine]]
qubit   = "q1"
A       = 11.309734   # 2*pi*1.8
omega_m = 6.283185    # 2*pi*1.0  (= q1-qe detuning)
phi     = 0.0
```

Unlike step (which parks/latches after each swap), sine drives a continuous Rabi
oscillation q1 <-> qe.

Physics: constant exchange couplings `g (b_i' b_j + b_i b_j')` in H0; each tuned
qubit adds a deviation term `(omega_i(t) - omega_i0) n_i`. `mesolve` with
`c_ops = sqrt(kappa) a` (resonator) + `sqrt(gamma) sigma-` (qubits). Frequencies
and rates are angular (rad/ns); times in ns. A resonator-bus topology (couple
q1-re, q3-re and tune both qubits onto omega_r) is a natural extension.

```bash
julia studies/tuned_transfer/run.jl
julia studies/tuned_transfer/export.jl
```
