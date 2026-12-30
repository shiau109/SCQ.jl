# trotter_chain

What a chain source -> relay -> sink does when it is stepped: swap source-relay, swap relay-sink, then empty the relay into
its resonator by modulating its flux. The populations of all four elements after every step, for both ends excited, one of
them, or none; the weight of the slow decay (`w_s`); and how much the sink feeds back into the source.

What the reset leaves in the relay is not an input. It follows from the tone, the resonator and the timing, in the lab frame
with the full coupling (`SCQ.Dynamics`), T1, Tphi and kappa included. One step is computed once, as a map of density matrices,
and repeated.

## Task

| section | keys |
|---|---|
| `[chain]` | `source`, `relay`, `sink`, `resonator`: elements of `[model]`; `first`, `second`: the couplings source-relay and relay-sink, on during their swap only |
| `[swap]` | `theta_first`, `theta_second` (rad), `width`, `gap` (ns, after each swap) |
| `[reset]` | `flux_amp` (Phi0), `freq` (GHz), `width` (ns); optional `after` (ns without a pulse), `phase` (turns) |
| `[step]` | optional `extra`: ns that belong to a step and to no pulse |
| `[run]` | `steps`; optional `window` = `[first, last]` step for `w_s`, `phase_error` (rad per step, on top of the compensation), `dt` and `slice` (ns) |
| `[[sweep]]` | up to two: `parameter` = `swap.ratio` ((theta_first / theta_second)^2 at a fixed `theta_second`), `reset.freq`, `reset.flux_amp`, `reset.after`; `values`, an axis |

- **The swaps are set, not given.** The study moves the relay to where it meets its partner, with the shift by the resonator,
  and makes the switched coupling as strong as the angle asks. Any other coupling of the device stays on all the time: add one
  to a twin to see what a coupler that does not close does.
- **The phase between source and sink** is taken out every step, at the value that brings most of the source to the sink, as
  the scan of the experiment finds it.
- **The bare frequency of the resonator belongs to the model.** `Fock(2)` and `Fock(3)` shift it by about 2 MHz against each
  other, which moves the best tone by 0.5 MHz: look for the best tone in the model you use.
- **A volt of the tone is not a volt of a pulse.** A line that weakens 360 MHz moves the resonance: set `flux_amp` from the
  tone at which the relay is measured to empty.

## Output

`population` (step x element x prepared x sweeps), `w_s` (P11 / P01 of the sink above the empty chain, over the window, each
step weighted by what |01> keeps), `w_s_limit` (the same after 100 steps), `source_from_sink` (the source with only the sink
excited, steps 5 to 20; zero in a one-way chain), `left_relay`, `left_amplitude_*` (what one reset leaves),
`loop_re`, `loop_im`: the amplitude m that a relay emptied to m would need for the back flow found. The reset, the resonator and
a coupling that stays on all count in it. A population shows only `loop_re` and the size of `loop_im`, not its sign.

The phase of m turns once in 1 / (f_relay - f_sink), a few ns: with a step length known to 10 ns only its size can be
predicted, not its direction.

`w_s_limit` is only good when |01> after 100 steps is still far above rounding.
