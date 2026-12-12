# qq_coupling

ZZ between two coupled transmons while one of them is tuned, from the dressed levels of the full
model, next to the second-order formula. The formula diverges where the numerical result does not, and
is off by more than 10% within a few couplings of a crossing.

`[sweep]`: `pair` (two elements), `tune` (the tunable one), and an axis `f01` (GHz) or `flux` (Phi0).

Output (GHz): `zz`, `zz_perturbative`, `g01`, `shift_a` (the shift of the first qubit's f01 by the
other), and the bare `f01_a`, `f01_b`, for every `flux`. A gap (NaN) marks a crossing, where the
states have no names.
