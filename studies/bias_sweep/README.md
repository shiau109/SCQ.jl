# bias_sweep

What a measurement would see against a standing bias, or against ng: any observable of the package at every point of
one axis, from the full model. No time evolution.

## Task

| section | keys |
|---|---|
| `[sweep]` | `line` (a flux line, V) or `ng` (a transmon); `values`, an axis |
| `[observe]` | `list`: an observable and its elements, such as `"f01 q1"`, `"chi q1 r1"`, `"zz q1 q2"`. Observables: f01, f12, alpha, f_r, chi, zz, g01, kappa, T1 |

`[at]` holds the other biases. An ng that the device knows only as an interval must be given there, or swept.

## Output

`output/results.h5`: `x`, `values` (observable x point, in the unit of `units`), `questions`. NaN where a dressed level
has no name, next to a crossing.

The exploration of the web page is this computation; "Save as a simulation" there writes this task.
