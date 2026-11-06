# MIST study (`studies/mist`)

Measurement-Induced State Transition pipeline for the driven qubit-resonator
system. Required device parameters (former category `driven_qr`): qubit +
resonator + coupling + drive + waveguide. This is the reference study for the
conventions in `../../CONVENTIONS.md`.

## Layout

```
mist/
├── run.jl          # compute entry  (case dir -> output/)
├── export.jl       # export entry   (output/ -> figures); SCQ primitives only
├── workflow.jl     # the MIST workflow (module MISTOrchestrator), built on `using SCQ`
├── run_mist.ipynb  # interactive compute entry (same workflow)
├── plot_mist.ipynb # interactive export entry
├── WORKFLOW.md     # detailed pipeline notes
├── task_config_example/  # richer task TOMLs (paper_q1_*); canonical: paper_q1_v2_example.toml;
│                         #   paper_q1_photon_square.toml gives n(t) directly (square)
└── example/        # bundled sample case directory (env-check / template)
    ├── device_config.toml
    └── task_config.toml
```

`workflow.jl` lives here (not in `src/`) per the CONVENTIONS promotion rule:
study workflows move into the package only once mature and reused by 2+ studies.
It depends only on `SCQ` primitives (components, solvers, storage, config).

## Run

A *case directory* holds fixed-name `device_config.toml` + `task_config.toml`;
results go to `<case>/output/`.

```bash
# environment check -- runs the tiny bundled example/
julia studies/mist/run.jl
julia studies/mist/export.jl

# a real run -- point at an external case directory (kept out of git)
julia studies/mist/run.jl  /path/to/my_case
julia studies/mist/export.jl /path/to/my_case
```

Output layout: `<case>/output/device/<experiment_name>/{grid|list}/...` (the
standard MIST storage tree, rooted in the case directory; configs at the case
root provide provenance). `<experiment_name>` comes from `[metadata]`.

The notebooks (`run_mist.ipynb` / `plot_mist.ipynb`) are the interactive
equivalents; they `include("workflow.jl")` and drive the same functions.
