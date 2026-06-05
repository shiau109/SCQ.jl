# coupled_qr / qr_coupling

Undriven qubit-resonator coupling: diagonalize the static dispersive
Hamiltonian and label dressed eigenstates by their dominant bare |q,n>.
Category `coupled_qr`: needs qubit + resonator + coupling parameters (no drive).
See `../../../CONVENTIONS.md`.

- `run.jl` / `export.jl` -- case-dir compute / figures
- `workflow.jl` -- `run_qr_coupling`, `dominant_bare_state` (module `QRCouplingStudy`)
- `qr_coupling.ipynb` -- interactive entry (dispersive-shift plots, etc.)
- `example/` -- env-check case dir (device_config.toml + task_config.toml)

```bash
julia studies/coupled_qr/qr_coupling/run.jl
julia studies/coupled_qr/qr_coupling/export.jl
```
