# How the MIST study works

The resonator field is a classical amplitude alpha(t), so the transmon sees

    H(t) = H_q + 2 g |alpha(t)| cos(2 pi f_d t) Q.

## Stage 1: the Floquet basis

For every ng, the modes of U(T, 0) on a grid of drive amplitudes `0, amp_step, ...` up to the first point
at or above the largest `2 g |alpha|` of the sweep. Each undriven level is followed along the grid:

- `adiabatic`: the mode closest to the one at the previous amplitude;
- `bare`: the mode closest to the undriven level itself.

Both use the same modes, so asking for both costs nothing extra.

No mode is given to two levels: the largest overlap is assigned first (`SCQ.Floquet.track`), and the modes
are orthonormal, so the populations of all levels add up to 1. Where the drive mixes levels strongly, the
largest overlap of a level can be below 1/2. This is common for the levels above |1> at high photon
numbers. Their labels are then a convention: read which level the qubit ended in after the pulse.

## Stage 2: the projection sweep

For every point (ng, and drive rate or photon number), and for the transmon prepared in |0> and in |1>:

1. alpha(t) in closed form (`SCQ.Fields`): the response to the drive, with the resonator at `f_r` for
   |0> and at `f_r - 2 chi` for |1>; or the given square photon number, the same for both.
2. The Schrodinger equation in the lab frame. The solver stops at every jump of the pulse.
3. The state at every sample time, projected on the modes at the nearest amplitude of the grid. The
   samples fall on whole drive periods, where the modes of U(T, 0) are the Floquet modes.

## Files and caching

```
output/grid/floquet.h5                       grid mode: one basis for the whole sweep
output/grid/evolution/i001_j001_<point>.h5   states
output/grid/populations/summary.h5           populations: ng x level x time x mode
output/list/point_001_<point>/               list mode: floquet.h5, evolution.h5, populations.h5
```

Every file carries a `params_hash`. The Floquet file depends only on Ec, Ej, the model, the drive
frequency, the references, ng and the amplitudes. So a new pulse or time window recomputes stage 2 and
keeps stage 1, unless the largest amplitude changes. The other files depend on everything. A list
point does not depend on the other points of the list.

`overwrite` decides about files with another hash: `ask` once for all, `skip` (keep, with a warning) or
`force` (recompute everything). A kept Floquet file is used with the amplitude grid stored in it.

**The hash does not see the code**, except the rule that names the modes (`LABEL_RULE`). After a change of
the code that alters results, rerun with `force`.

## Known approximations

- **Nearest amplitude.** A state is projected on the modes of the nearest grid point, not of its exact
  amplitude. Where two populated modes change quickly, this shows as a beating on a constant plateau,
  proportional to the mismatch (up to half a step). Plateau averages are not affected. On paper_q1 at
  ng = 0.37 and n = 2075.2, a mismatch of 0.038 rad/ns gives a peak-to-peak of 0.085, and 0.025 rad/ns
  gives 0.056. Refine `amp_step` when single samples matter.
- **The phase of alpha is dropped.** In a detuned transient that phase drifts, which shifts the drive
  frequency the transmon sees. Its effect on the populations has not been measured.
- **The field is not changed by the transmon** beyond the fixed shift chi of its initial state.

## Compared with the version before 2026-12-13

The numbers agree. With the old solver tolerances, populations matched to 2.5e-6 on a constant
drive, a three-step pulse on a grid, and a given photon number. On the paper's ThreeStep run
(paper_q1, 12 levels, 8000 ns, ng = 0, 0.25 and 0.5, all 21 amplitudes) the populations after the
pulse agree to 0.0076 with the old tolerances and to 0.0099 with the new ones.

Two things are different on purpose:

- With a constant drive, |1> now sees the resonator at its own frequency, as it already did with a
  pulse.
- The solver runs at reltol 1e-9 (the default was 1e-6). The default let the norm of |1> grow by
  2.2e-3 over 8000 ns, so a population could read 1.003; now the drift is 2e-6. This moves results
  after the pulse by up to 0.006.

Old files stay readable, but their hashes do not match, so a rerun recomputes them.

## Compared with the version before 2026-12-28

Every level took the mode it overlaps most, on its own. On paper_q1 (12 levels, `bare`) two levels then
shared a mode at 31 % of the (ng, amplitude) points, nearly always two levels above |1>, and the summed
population went from 0 to 2. `adiabatic` had no duplicate there. The labels of |0> and |1> move at 0.004 %
and 0.06 % of the points, so the population outside the prepared state hardly changes.
