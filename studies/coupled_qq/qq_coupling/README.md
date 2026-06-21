# coupled_qq / qq_coupling

Static qubit-qubit (ZZ) coupling: approximate each transmon as a Duffing
oscillator, diagonalize the coupled two-qubit Hamiltonian, label the lowest
dressed states by their dominant bare |q1,q2>, and extract the cross-Kerr
(chi) and ZZ shifts -- perturbative vs numerical.
The interaction is the transverse / XY (exchange) coupling
`g(a1' a2 + a1 a2')` built by the `ExchangeCoupling` composite; the device
config tags it `type = "exchange_coupling"`.

The computation is swept over the qubit-qubit detuning `Delta = omega1 - omega2`
(qubit 2 fixed, `omega1 = omega2 + Delta`): add a `[sweep]` block to the task
config to scan chi/ZZ vs detuning, or omit it for a single nominal operating
point (the degenerate length-1 sweep). Output arrays are over the Delta axis.

Category `coupled_qq`: needs two qubits + a qubit-qubit exchange coupling
(no drive). See `../../../CONVENTIONS.md`.

- `run.jl` / `export.jl` -- case-dir compute / figures (chi & ZZ vs Delta)
- `workflow.jl` -- `run_qq_coupling`, `qq_chi_zz`, `find_dressed_index` (module `QQCouplingStudy`)
- `qq_coupling.ipynb` -- interactive entry (coupling-operator heatmap, chi/ZZ vs Delta)
- `example/` -- env-check case dir (device_config.toml + task_config.toml)

```bash
julia studies/coupled_qq/qq_coupling/run.jl
julia studies/coupled_qq/qq_coupling/export.jl
```
