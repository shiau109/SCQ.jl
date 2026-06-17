# coupled_network / switched_transfer

Open-system dynamics of a small qubit+resonator network with **step-switched
exchange couplings**. Prepare a qubit in |e>, switch the couplings on/off as box
pulses (a transfer protocol), and watch the excitation move through the graph.

Example device: three 2-level qubits + one resonator, star-coupled at q2
(q1-q2, q2-q3, q2-r2). Sequentially switching q1-q2 then q2-q3 transfers the
excitation q1 -> q2 -> q3; `export.jl` plots the population of every element
(qubit P_e solid, resonator photon number dashed) with the switch windows shaded.

Category `coupled_network`: open-system dynamics of an arbitrary qubit+resonator
graph (qubits + resonator + couplings, with decay). See `../../../CONVENTIONS.md`.

- `run.jl` / `export.jl` -- case-dir compute / figures
- `workflow.jl` -- `build_coupled_system`, `run_switched_transfer`
  (module `SwitchedTransferStudy`); a generic device-graph builder that assembles
  `H(t)` (QobjEvo box-gated couplings), `psi0`, `c_ops`, `e_ops`
- `switched_transfer.ipynb` -- interactive entry
- `example/` -- env-check case dir (device_config.toml + task_config.toml)

Physics: exchange couplings `g (b_i' b_j + b_i b_j')`; `mesolve` with
`c_ops = sqrt(kappa) a` (resonator) + `sqrt(gamma) sigma-` (qubits). Frequencies
and rates are angular (rad/ns); times in ns.

```bash
julia studies/coupled_network/switched_transfer/run.jl
julia studies/coupled_network/switched_transfer/export.jl
```
