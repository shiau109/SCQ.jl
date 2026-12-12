# qr_coupling

Dressed levels of a transmon coupled to a resonator, without a drive.

`[pair]`: `qubit`, `resonator`, `photons` (highest photon number, default 3). Give the resonator several
more Fock levels than that.

Output (GHz): `bare`, the transmon alone; `dressed` (transmon level x photon number);
`resonator_step`, the energy of one more photon for each transmon level. A value is NaN where the state
has no name, near an avoided crossing. The run prints f_r with the qubit in 0, and chi.
