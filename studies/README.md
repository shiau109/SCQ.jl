# Studies

Each study answers one kind of question about a twin. How a study and a case are organized, and the
`[twin]`, `[model]` and `[at]` sections that every task has, is in `../CONVENTIONS.md`.

```powershell
julia -t auto studies/<study>/run.jl    [<case-dir>]     # writes <case-dir>/output/results.h5
julia         studies/<study>/export.jl [<case-dir>]     # writes <case-dir>/output/plots/
```

| study | question | needs |
|---|---|---|
| `bias_sweep` | f01, anharmonicity, chi, ZZ or another observable against a flux bias or ng | the elements asked about |
| `transmon_spectrum` | levels against ng or Ej/Ec, exact and Duffing | a transmon |
| `qr_coupling` | dressed levels of a transmon and a resonator, and the resonator frequency against photon number | a transmon, a resonator, their coupling |
| `qq_coupling` | ZZ and exchange shift while one transmon is tuned | two coupled transmons, one tunable |
| `transfer` | where an excitation goes while couplings are switched, qubits are tuned, or a flux is modulated | any network; what moves must be a tunable transmon |
| `idle_points` | where the qubits and couplers of a chip should idle: which frequencies disturb each other when all are driven, and which CZs stay within reach | two or more tunable transmons with their flux lines; for ZZ their couplers |
| `cz_gate` | where a flux-activated CZ sits, its uncertainty, the amplitudes to start tuning from, what late or slow flux lines do to it, and which causes make its error in random circuits | two tunable transmons, a tunable coupler, their flux lines |
| `readout_pulse_shaping` | the resonator field under a shaped pulse, for the qubit in 0 and 1 | a transmon, a resonator with kappa, a drive line |
| `readout_neighbours` | what reading one qubit does to the phase of the others on its feedline, and which pulse edges avoid it | two or more transmons, each with a resonator with kappa |
| `readout_limit` | how many photons a readout may use before it throws the qubit into higher levels, at every offset charge | a transmon, a resonator with kappa, their coupling |
| `floquet_hybridization` | quasienergies of a driven transmon and how strongly 0 and 1 hybridize | a transmon |
| `trotter_chain` | what a chain source -> relay -> sink does when the relay is emptied into its resonator after every step: the slow decay, and what flows back | three transmons in a row (the middle one tunable), the middle one's resonator with kappa, T1 and Tphi |
| `mist` | measurement-induced state transitions: populations of the Floquet modes during a readout | a transmon, a resonator with kappa, their coupling |

To find Ec and Ej from a measured f01 and anharmonicity, no study is needed: `transmon_from(f01, alpha)`.

Earlier studies and where they went (2026-12-13): `switched_transfer`, `tuned_transfer`,
`parametric_drive` and `parametric_2Q1C` are cases of `transfer` (`example_gates`, `example_steps` and
`example_repeat`, `example_resonator`, `example_coupler`). `duffing_to_transmon` is `transmon_from`.
