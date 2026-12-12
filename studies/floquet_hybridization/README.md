# floquet_hybridization

Floquet modes of a driven transmon against the charge drive amplitude, without time evolution. The
observable is `Theta = 1 - |<c|psi>|^2` for the computational states (arXiv:2501.09161, Eq. S30): near 0
away from a resonance, 1/2 on one.

`[drive]`: `element`, `freq`, `amp_step`, `amp_max` (GHz), `reference`:

- `"bare"` compares each mode with the undriven state, so the smooth ac Stark background is included;
- `"adiabatic"` compares it with the mode at the previous amplitude, so resonances are narrow spikes
  whose height depends on `amp_step`.

`[sweep]`, optional: `ng` and `ej_ec_ratio` axes. With several Ej/Ec the export draws maps.

Keep at least as many levels as the cosine well holds, about `sqrt(8 Ej/Ec) - 1`: the resonances this
study looks for involve the top of the well. The run warns when the model has fewer.

Output: `theta` and `quasienergy` (amplitude x mode x ng x Ej/Ec x reference), `stark_ratio` (Eq. S37).
