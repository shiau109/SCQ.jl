# transmon_spectrum

Levels of one transmon, relative to its ground state, against its gate charge or its Ej/Ec. The dashed
lines are the Duffing oscillator with the same f01 and anharmonicity at each point, so the gap between
the two shows only what the Duffing model leaves out.

`[sweep]`: `element`; `variable` = `"ng"` or `"ej_ec_ratio"` (Ec is kept); `values`, an axis. Model the
element with `Charge`.

Output: `x`, `levels` and `levels_duffing` (level x point, GHz).
