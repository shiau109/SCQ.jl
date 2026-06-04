# driven_r / readout_pulse_shaping

Analytic intracavity-field evolution for shaped readout pulses (Square /
TwoStep / ThreeStep) with optional amplitude + phase correction. Category
`driven_r`: driven resonator (resonator + waveguide + readout drive).
See `../../../CONVENTIONS.md`.

- `run.jl` / `export.jl` -- case-dir compute / figures (V(t), <n>(t), dn/dt, phase portrait)
- `workflow.jl` -- `run_readout` (module `ReadoutStudy`), wraps `shaped_readout_field`
- `readout_pulse_shaping.ipynb` -- interactive entry (incl. Square-limit check vs coherent_resonator_field)
- `example/` -- env-check case dir

```bash
julia studies/driven_r/readout_pulse_shaping/run.jl
julia studies/driven_r/readout_pulse_shaping/export.jl
```
Conditional |g>/|e> responses: call shaped_readout_field twice with omega_d shifted by +/- chi.
