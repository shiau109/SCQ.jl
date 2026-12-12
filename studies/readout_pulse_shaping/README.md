# readout_pulse_shaping

The field in a readout resonator under a square, two-step or three-step pulse, for the qubit in 0 and
in 1. The resonator frequencies are the dressed ones of the twin; the solution is closed form
(`SCQ.Fields`). The field is classical: the qubit does not react to it. That is what `mist` is for.

`[at]` sets the drive on the resonator's line: `rabi` is the drive rate epsilon, `freq` its frequency.
`[readout]`: `qubit`, `resonator`, `line`, `t_end`, `dt`. `[pulse]`: `shape`, `Du` (end of the main part,
counted from `ti`), `first` and `third` (lengths of the correction steps), `phase_correction`.

Output: `field_re`, `field_im` (qubit state x time); the photon number is their squared modulus.
