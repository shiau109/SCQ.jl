# coupled_qq / qq_coupling

Static qubit-qubit (ZZ) coupling: approximate each transmon as a Duffing
oscillator, diagonalize the coupled two-qubit Hamiltonian, label the lowest
dressed states by their dominant bare |q1,q2>, and extract the cross-Kerr
(chi) and ZZ shifts -- perturbative vs numerical.
The interaction is the transverse / XY (exchange) coupling
`g(a1' a2 + a1 a2')` built by the `ExchangeCoupling` composite; the device
config tags it `type = "exchange_coupling"`.
Category `coupled_qq`: needs two qubits + a qubit-qubit exchange coupling
(no drive). See `../../../CONVENTIONS.md`.

- `run.jl` / `export.jl` -- case-dir compute / figures
- `workflow.jl` -- `run_qq_coupling`, `find_dressed_index` (module `QQCouplingStudy`)
- `qq_coupling.ipynb` -- interactive entry (coupling-operator heatmap, chi/ZZ)
- `example/` -- env-check case dir (device_config.toml + task_config.toml)

```bash
julia studies/coupled_qq/qq_coupling/run.jl
julia studies/coupled_qq/qq_coupling/export.jl
```
