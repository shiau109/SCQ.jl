# The web page

Run the studies of this repository from a browser, and look at every simulation that was run.

```powershell
julia --project=web -e "using Pkg; Pkg.instantiate()"     # once, and after an update
Copy-Item web/config.example.toml web/config.toml          # then set the data directory and the twins
julia web/serve.jl
```

Then open http://127.0.0.1:8150/. Stop it with Ctrl+C. The first simulation after a start takes about a
minute longer, because the code is compiled; the ones after it do not.

## On a server

The same three steps on Linux (tried with Julia 1.13):

```bash
julia --project=web -e 'using Pkg; Pkg.instantiate()'
cp web/config.example.toml web/config.toml     # data directory, twins, threads, and [scqo] with the viewer's address
julia web/serve.jl
```

Keep `host = "127.0.0.1"` and open it from your own computer through SSH, because the page has no login:

```bash
ssh -L 8150:127.0.0.1:8150 <server>            # then http://127.0.0.1:8150/ in your browser
```

The page and the process that computes take 1 to 1.5 GB of memory each. Back up the data directory: it is the only copy
of the simulations.

## Pages

**Simulations**: every simulation with its figure, device, source of the parameters and status.

**New simulation**: pick a study, a device and the settings.

- The device comes from the study's example, from an earlier simulation, or from a twin listed in the
  configuration. Every value can be changed; a changed twin becomes a typed-in device, the twin stays as it is.
- With another device, its elements are fitted into the settings by type and coupling, and their flux lines and
  couplings follow. The numbers are not converted. Sections with values measured on the old device
  (`[anchor]`, `[field]`) are switched off.
- **Measured values** (when the configuration names an SCQO viewer and the twin has a `scqo.toml`): the present
  standing biases and frequencies of the chip, beside what the settings have now. Tick what to take. A stored
  frequency is offered only when a run measured it with every flux line where it stands now; of several, the
  newest. One that only another element's line has left behind can be ticked on purpose. They go into `[at]`,
  `[anchor]` and, for `mist`, `[field]`. Nothing is written to SCQO.
- The form changes values in the text of `task.toml` and `design.toml`; the text can be edited directly.
- The settings are read by the study itself before Run is possible, so a wrong key or name shows at once. What only
  shows while computing (no crossing in the search window) still fails later, with its reason.

**One simulation**: figures, numbers, log, the settings and parameters it used, and the code version. "Again with
the latest values" starts a new one from it and shows what has changed on the chip since.

**Comparison**: two simulations of one study side by side, with the settings, parameters and results that differ.

**Twins**: how well a version describes its measurements, one line per quantity, with the ones that do not fit first;
the parameters with their uncertainty, how each is known and how far it moved from the design; the fits and versions.
A measurement is compared in the model it was fitted with. It fits within 3 times its error. One that the version was
not fitted to must also be further off than the version's own uncertainty before it counts as not fitting.

**Explore**: pick a qubit, a pair or a coupler, move biases and parameters, and see f01, anharmonicity, chi or ZZ at
once, with the measurements drawn in. Nothing changes the twin. "Save as a simulation" keeps what is shown (the study
`bias_sweep`); "Take this device to a new simulation" starts any other study with the device and the biases as they are.

## A simulation on disk

One directory below the data directory, never changed after it has ended except for its title and note:

| file | what |
|---|---|
| `record.json` | study, status, who asked, where the parameters came from, code version, threads, time |
| `task.toml`, `device/` | a complete case: the settings, and a copy of the parameters (for a twin: the version and its ancestors, which hold the uncertainties) |
| `measured.json` | the whole answer of SCQO, when measured values were taken from it |
| `log.txt` | what the study printed |
| `output/` | results and figures |

`julia studies/<study>/run.jl <directory>` computes it again without the page. Removing one on the page moves it to
`deleted/` in the data directory; empty that by hand. There is no database.

Results from the command line are taken in with `julia web/import.jl <case-dir> [--title "..."]`. It copies the
case. What was not recorded then stays "not recorded".

## Limits

- **No login.** Anyone who reaches the address can start and remove simulations. The default address is this
  machine only.
- One simulation runs at a time, in a process of its own, with half of the cores unless `threads` says
  otherwise; on Linux it gives way to other programs (`nice`).
- When the server stops, the running simulation ends and is marked interrupted; waiting ones start at the next start.
- After an update of the code, restart the server. The page says when that is needed.

## Code

`src/studies.jl` (what can be run), `src/simulations.jl` (the directories), `src/scqo.jl` (measured values), `src/explore.jl` (the twin and exploration pages), `src/runner.jl` (the queue), `src/server.jl` (HTTP), `worker.jl` (the process that computes), `static/` (the page: plain JavaScript, no build step).

```powershell
julia --project=web web/test/runtests.jl cases      # these three can run side by side
julia --project=web web/test/runtests.jl server
julia --project=web web/test/runtests.jl queue
node --test web/test/tasktext.test.mjs web/test/names.test.mjs
```

A new study appears on the page when its directory has a `study.toml` and its `workflow.jl` has a `read_case`
(see `../CONVENTIONS.md`).
