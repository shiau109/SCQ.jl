# AI Context — SCQ.jl

> **Purpose:** This file gives AI assistants the project context so you don't have to re-explain every session. Read this first before doing any work.

---

## 1. Project Overview

**SCQ.jl** (Superconducting Circuit Quantum) is a Julia-based simulation toolkit for **transmon qubits** and **circuit QED** systems. The author is a PhD student in quantum computing / superconducting qubit physics.

> Cross-repo terminology (Experiment / probe / estimator / **model**) is defined in `D:\github\SCQO\CLAUDE.md` → Terminology. SCQ.jl is the **simulation / model** side: it builds the physics **models** that scqat's estimators fit and that a simulated probe runs forward.

### Primary Research Targets

| Area | Description |
|------|-------------|
| **MIST Semiclassical Model** | Semiclassical qubit–resonator interaction: treats the resonator field classically (coherent state α(t)) while keeping the transmon quantum. Fan diagrams, dressed-state tracking, adiabatic evolution analysis. |
| **Floquet Analysis** | Driven transmon analysis using Floquet–Fourier decomposition. Build extended Floquet Hamiltonians, track quasienergies vs drive amplitude, map bare ↔ Floquet states. |
| **Transmon Characterization** | Charge-basis and energy-basis transmon Hamiltonians, energy spectra, charge dispersion, anharmonicity, charge-matrix elements, gate-charge sweeps. |

---

## 2. Tech Stack

| Component | Details |
|-----------|---------|
| **Language** | Julia |
| **Quantum Library** | [QuantumToolbox.jl](https://github.com/qutip/QuantumToolbox.jl) — `Qobj`, `sesolve`, `mesolve`, `eigenstates`, `QobjEvo`, `tensor`, `basis`, `destroy`, `qeye` |
| **Plotting** | CairoMakie |
| **Linear Algebra** | LinearAlgebra, SparseArrays (for large Hilbert spaces) |
| **Config Parsing** | TOML (stdlib) |
| **Data Storage** | HDF5 (`.h5` files for sweep results) |
| **Notebooks** | Jupyter `.ipynb` — primary user interface |

---

## 3. Repository Structure

```
SCQ.jl/                          ← repo root IS the `SCQ` Julia package
├── Project.toml                 ← package manifest (name = "SCQ", deps + compat)
├── .github/
│   └── copilot-instructions.md  ← Pointer to CLAUDE.md
├── CLAUDE.md                    ← Project guide (this file); Claude Code entry point
├── CONVENTIONS.md               ← How code & studies are organized (studies/ layer)
│
├── src/                             ← The SCQ package source (was `module/`)
│   ├── SCQ.jl                       ← Package entry: includes + @reexports every submodule below
│   ├── SimulationConfig.jl          ← TOML config loader (zero physics deps)
│   ├── components/                  ← Component parameter structs
│   │   ├── bare/                    ← Atomic components (no struct deps)
│   │   │   ├── Transmon.jl          ← Transmon Hamiltonian (charge & energy basis)
│   │   │   ├── Resonator.jl         ← Bare resonator (omega only)
│   │   │   ├── Qubit.jl             ← Bare 2-level qubit (omega, gamma; dim=2)
│   │   │   ├── Driving.jl           ← Drive + pulse-shape parameter structs
│   │   │   └── DuffingOscillator.jl ← Duffing (Fock-basis) transmon approximation
│   │   └── composite/               ← Composite components (built from bare)
│   │       ├── TransmonResonator.jl  ← Transmon–resonator link parameters
│   │       └── ResonatorWaveguide.jl ← coherent_resonator_field, shaped_readout_field
│   └── simulations/                 ← Problem solvers (use components + math tools)
│       ├── QR_coupling/             ← Qubit–resonator coupling simulations
│       │   ├── Semiclassical.jl     ← MIST semiclassical simulation & analysis
│       │   ├── MISTOrchestrator.jl  ← Two-phase MIST pipeline (Floquet basis + projection sweep)
│       │   └── MISTStorage.jl       ← Paths, hashing, HDF5 I/O, overwrite preflight
│       ├── Floquet.jl               ← Floquet–Fourier Hamiltonian & eigenvalue tracking
│       └── ParametricDrive.jl       ← Parametric / flux-modulated drives
│
├── devices_config/              ← Device TOML files (physical models)
│   ├── paper_q1.toml            ← Paper qubit 1 (qubit1 + res1 + coupling + drive)
│   ├── paper_q2.toml
│   ├── single_transmon.toml
│   ├── flux_transmon.toml
│   └── README.md
│
├── studies/                     ← Topical simulation studies (see CONVENTIONS.md;
│   │                              index: studies/README.md — what each study
│   │                              computes + its required device-parameter set)
│   ├── README.md                ← study index
│   ├── duffing_to_transmon/     ← Ej/Ec(ng) fit + Duffing-vs-transmon spectra (Duffing omega, alpha)
│   ├── transmon_spectrum/       ← eigen-spectrum vs ng or Ej/Ec + Duffing overlay (transmon Ec, Ej, ng)
│   ├── qr_coupling/             ← static dispersive spectrum, dressed-state labeling (qubit+resonator+coupling, undriven)
│   ├── qq_coupling/             ← static QQ/ZZ coupling, cross-Kerr (chi) + ZZ (two qubits+exchange coupling, undriven)
│   ├── switched_transfer/       ← step-switched couplings, excitation transfer (qubit/resonator network, open-system)
│   ├── parametric_drive/        ← parametric (flux-modulation) sim + sweep (flux-driven qubit+resonator)
│   ├── parametric_2Q1C/         ← two data qubits + tunable coupler, parametric-modulation transfer (Duffing q1+q2+coupler, g_const exchange couplings)
│   ├── readout_pulse_shaping/   ← shaped intracavity field Square/TwoStep/ThreeStep (driven resonator+waveguide)
│   └── mist/                    ← MIST pipeline (reference study; WORKFLOW.md + task_config_example/)
│
├── data/                        ← Precomputed sweep results (.h5)
└── tmp/                         ← Temporary/scratch files (IGNORE)
```
Each study folder: `run.jl` (case-dir compute -> `output/results.h5`),
`export.jl` (figures from `output/`), `workflow.jl` (compute module on
`using SCQ`), `example/` (bundled env-check case dir: `device_config.toml` +
`task_config.toml`), and `README.md` (states the study's required
device-parameter set). A notebook is an optional interactive twin.

> **Note:** The `tmp/` folder contains temporary scratch files. Ignore all files in `tmp/` — do not read, modify, or reference them.

---

## 4. Key Design Conventions

> See **`CONVENTIONS.md`** (repo root) for the governing rules on the `studies/`
> layer: the `src/` (library) vs `studies/` (workflow) split, what a "study" is,
> the case-directory run model, and config/output conventions.

### 4.1 Units
- **Config files (TOML):** all frequencies in **GHz**, times in **ns**.
- **No automatic unit conversion:** `SimulationConfig` returns values as-is from the TOML. Users handle ×2π conversion when constructing physics structs if needed.
- Energies follow the convention $E = \hbar\omega$ with $\hbar = 1$, so energy and angular frequency are interchangeable.

### 4.2 Configuration-Driven Workflow
1. **Input:** Simulation parameters live in `.toml` files (human-readable, version-controllable).
2. **Interface:** Jupyter notebooks (`.ipynb`) are the user-facing layer — the user specifies the config file path and runs cells.
3. **Output:** Simulation results are saved to `.h5` (HDF5). Plots are generated from stored results via CairoMakie.

### 4.3 Code Style
- Use `Base.@kwdef struct` for parameter structs (allows keyword construction with defaults).
- Modules are organized by role under `src/`: parameter structs live in `components/{bare,composite}/` (bare = atomic, composite = built from bare), problem solvers live in `simulations/`.
- **The repo root is the `SCQ` Julia package.** Submodules are included and `@reexport`ed by `src/SCQ.jl`, so notebooks load everything with a single `using SCQ` — no `include("...jl")` / `using .Foo` relative paths. Inside `src/`, a submodule references a sibling via `using ..Sibling` (e.g. `MISTOrchestrator` uses `..Floquet`); `src/SCQ.jl` includes them in dependency order (bare → composite → SimulationConfig → simulations, with `MISTOrchestrator` last).
- **Notebook setup cell** (location-independent — works no matter where the notebook lives in the tree):
  ```julia
  import Pkg
  ROOT = dirname(Base.current_project(@__DIR__))   # repo root (holds Project.toml)
  Pkg.activate(ROOT)
  using SCQ                                          # all submodule exports in scope
  using QuantumToolbox, CairoMakie                  # external pkgs the notebook needs
  ```
  Use `joinpath(ROOT, "devices_config", "...")` for device TOMLs and `joinpath(@__DIR__, "task_config", "...")` for task TOMLs so paths survive folder moves. To add a dependency: `julia --project=. -e 'using Pkg; Pkg.add("X")'`.
- Prefer sparse matrices (`spdiagm`, `sparse`) for Hamiltonians; dense `eigen` is fine for small truncated systems.
- `Qobj` wrapping: wrap final Hamiltonians/operators in `Qobj(...)` for QuantumToolbox compatibility.
- **No emoji.** Do not use emoji characters (e.g. 📌, ✅, 🚀, ⚠️) anywhere in this repo — source files, notebooks (markdown or code cells), comments, config files, commit messages, or chat responses. Use plain ASCII markers like `NOTE:`, `TODO:`, `WARNING:`, or section headers/separators (`# ---`) instead.

### 4.5 Config Architecture: Device + Task Separation
> **Two-file configuration system: Device defines the physical model, Task defines the simulation method.**

#### Device Config (`devices_config/*.toml`)
Describes the physical system — components, interactions, drives. **Physics
only**: numerical truncations like `n_charge_cut` / `n_energy_cut` are
*not* stored here, they live in the task config (see below).
```toml
[components.qubit1]
type = "transmon"
  [components.qubit1.physicsParams]
  Ec = 0.195
  Ej = 6.9225
  ng = 0.0

[components.res1]
type = "resonator"
  [components.res1.physicsParams]
  omega = 6.0
  kappa_i = 0.0

[interactions.r1_waveguide]
type = "waveguide"
target = "res1"
  [interactions.r1_waveguide.physicsParams]
  kappa_c = 0.0006

[interactions.q1_r1_coupling]
type = "coupling"
target_1 = "qubit1"
target_2 = "res1"
  [interactions.q1_r1_coupling.physicsParams]
  g = 0.1

[drives.res1_microwave]
type = "driving"
target = "res1"
  [drives.res1_microwave.physicsParams]
  amplitude = 0.05
  omega_d = 6.0
```

Each component's `type` field maps to a struct in `src/components/`:
- `"transmon"` → `TransmonPhyParams` + `TransmonSimParams`
- `"resonator"` → `ResonatorPhyParams`
- `"qubit"` → `QubitPhyParams` (resonator-like 2-level system; dim forced to 2)
- `"coupling"` → `TransmonResonatorPhyParams` (dispersive transmon-resonator
  coupling; carries `g` + `X_eff`)
- `"exchange_coupling"` → `ExchangeCouplingPhyParams` (transverse / XY exchange
  `g(sigma+_1 sigma-_2 + sigma-_1 sigma+_2) = (g/2)(X1 X2 + Y1 Y2)`; used for
  qubit-qubit links)
- `"waveguide"` → `ResonatorWaveguidePhyParams` (single `target` =
  resonator name; auto-detected by `load_mist_config` /
  `load_readout_config`).
- `"driving"` → `DrivingPhyParams`

#### Task Config (`*/task_config/*.toml`)
Specifies simulation method parameters and which device components to use.

**Single-component tasks** (e.g., eigenstate) use `active_component`:
```toml
[target]
active_component = "qubit1"

[simParams.qubit1]
n_charge_cut = 30
n_energy_cut = 12
```

The `[simParams.<component_name>]` block carries Hilbert-space truncations
(numerical convergence knobs) for the named component. The loader overlays
it onto the device-side component, so consumers see a single combined
NamedTuple via `cfg.component.simParams` / `cfg.qubit.simParams` / etc.
If the block is absent, `simParams` is `nothing` (or whatever the device
file provided, for backward compatibility).

**MIST tasks** use a unified config (`load_mist_config`) covering the two-phase
pipeline — Floquet basis (`[floquet]`) + projection sweep (`[pulse]`, `[time]`,
`[sweep]`). See `studies/mist/WORKFLOW.md` for the authoritative
description. Canonical example:
`studies/mist/task_config_example/paper_q1_v2_example.toml`.
```toml
[metadata]
experiment_name = "paper_q1_three_step_v2_example"

[target]
qubit_name     = "qubit1"
resonator_name = "res1"
coupling_name  = "q1_r1_coupling"
drive_name     = "res1_microwave"

[simParams.qubit1]
n_charge_cut = 30
n_energy_cut = 12

# Floquet basis (Stage A). Required.
[floquet]
method          = "propagator"   # "propagator" | "Shirley"
n_steps         = 1000           # propagator only
# M_replicas    = 12             # Shirley only
reference       = "adiabatic"    # "adiabatic" | "bare"
charge_amp_step = 0.0628         # GHz; upper bound derived from sweep

# Pulse envelope (Stage B). Optional — drop the whole [pulse] block to fall
# back to a constant cavity drive. NOTE: key is `shape`, not `pulse_shape`.
[pulse]
shape            = "ThreeStep"   # "Square" | "TwoStep" | "ThreeStep"
phase_correction = false
  [pulse.timing]
  time           = 6000
  ti             = 0
  Du             = 4000
  first_step_Du  = 100
  third_step_Du  = 100
  samples_per_ns = 10

# sesolve time grid (Stage C). Required.
[time]
stop_time         = 6000
period_multiplier = 50

# Sweep specification. Required.
[sweep]
mode             = "list"        # "grid" | "list"
overwrite_policy = "ask"         # "ask" | "skip" | "force"
  # mode = "grid": Cartesian product of axes
  [sweep.grid]
  n_g              = { min = 0.0, max = 0.5,  length = 92 }
  transmission_amp = { min = 0.0, max = 0.05, length = 20 }
  # mode = "list": explicit points
  [[sweep.list]]
  n_g              = 0.0
  transmission_amp = 0.03
```

**Readout tasks** target a resonator + readout drive and define a pulse envelope:
```toml
[metadata]
experiment_name = "readout_pulse_shaping"

[target]
resonator_name = "res1"
drive_name     = "res1_microwave"

[readout]
pulse_shape      = "ThreeStep"  # "Square" | "TwoStep" | "ThreeStep"
phase_correction = false

  [readout.timing]
  time           = 6000   # Total simulation time (ns)
  ti             = 0      # Pulse start (ns)
  Du             = 4000   # Main pulse duration (ns)
  first_step_Du  = 800    # First correction step duration (ns)
  third_step_Du  = 800    # Third correction step duration (ns), ThreeStep only
  samples_per_ns = 10     # Time-grid resolution (points per ns)
```
`load_readout_config` flattens `[readout]` + `[readout.timing]` into a single
`pulse` NamedTuple ready to splat into `PulseShapeParams`, and exposes any
remaining readout-physics scalars as `cfg.readout` (may be empty). If the
task TOML has no `[readout]` section, both `cfg.pulse` and `cfg.readout` are
`nothing` — callers branch on this to fall back to a constant
`coherent_resonator_field` drive.

#### Config Loader Architecture
- `SimulationConfig.jl` has **zero** physics module dependencies (only `TOML` stdlib).
- `load_device_config(path)` — generic device parser, returns nested NamedTuples.
- **Task-specific loaders** combine device + task config, extracting only relevant components:
  - `load_eigenstate_config(device_path, task_path)` — single component (`active_component`)
  - `load_qr_coupling_config(device_path, task_path)` — undriven qubit-resonator coupling (qubit, resonator, coupling); no drive/waveguide
  - `load_qq_coupling_config(device_path, task_path)` — undriven qubit-qubit coupling (qubit1, qubit2, coupling); no resonator/drive
  - `load_coupled_dynamics_config(device_path, task_path)` — open-system network dynamics (qubits, resonator, couplings, schedule of switched box couplings, time, initial)
  - `load_tuned_dynamics_config(device_path, task_path)` — open-system network dynamics with constant couplings + time-dependent qubit eigenfrequencies (qubits, resonator, couplings, frequency schedule (step|sine), time, initial); inverse of `load_coupled_dynamics_config`
  - `load_mist_config(device_path, task_path)` — unified MIST loader (qubit, resonator, coupling, drive, waveguide, floquet, pulse?, time, sweep)
  - `load_readout_config(device_path, task_path)` — readout pulse-shaping loader (resonator, drive, waveguide, pulse?, readout?)
  - `load_parametric_config(device_path, task_path)` — parametric / flux-modulation task
  - `load_parametric_2q1c_config(device_path, task_path)` — two data qubits + tunable coupler parametric-modulation task (ideal sine or flux pipeline); plain-GHz TOML, the single 2pi is applied by the study workflow
- Helpers: `expand_sweep(sweep)` materializes a sweep NamedTuple into points; `print_device_config(cfg)`, `list_configs(dir)`.
- Each returns a NamedTuple. No unit conversion. Optional sections are `nothing` when absent.

#### Notebook Usage Pattern
```julia
import Pkg
ROOT = dirname(Base.current_project(@__DIR__))
Pkg.activate(ROOT)
using SCQ   # re-exports Transmon, SimulationConfig, ... — no include() needed

cfg = load_eigenstate_config(joinpath(ROOT, "devices_config", "paper_q1.toml"),
                             joinpath(@__DIR__, "task_config", "APS_single_transmon.toml"))
t_params = TransmonPhyParams(; cfg.component.physicsParams...)
t_sim    = TransmonSimParams(; cfg.component.simParams...)
```

```julia
cfg = load_mist_config(joinpath(ROOT, "devices_config", "paper_q1.toml"),
                       joinpath(ROOT, "studies", "mist", "task_config_example", "paper_q1_v2_example.toml"))
t_params  = TransmonPhyParams(; cfg.qubit.physicsParams...)
t_sim     = TransmonSimParams(; cfg.qubit.simParams...)
res       = ResonatorPhyParams(; cfg.resonator.physicsParams...)
coupling  = TransmonResonatorPhyParams(; cfg.coupling.physicsParams...)
drive     = DrivingPhyParams(; cfg.drive.physicsParams...)
cfg.floquet.method        # "propagator" or "Shirley"
cfg.floquet.charge_amp_step
cfg.pulse                 # NamedTuple or nothing
cfg.time                  # (stop_time, period_multiplier)
cfg.sweep.mode            # "grid" or "list"
```

### 4.4 Typical TOML Config Structure

See **§4.5** for the Device + Task config format and examples.

### 4.6 Fast iteration / dev loop (avoid paying compile time every run)

`julia studies/.../run.jl <case>` is a fresh process, so the whole stack
(QuantumToolbox, CairoMakie, HDF5, ...) is JIT-compiled before a sub-second sim
runs -- the compile cost dominates and repeats on every invocation. To iterate
quickly, keep ONE warm Julia session and call the study's `main(case)`. Each
`run.jl` exposes `main(case)`; a `PROGRAM_FILE == @__FILE__` script guard keeps
`julia run.jl <case>` working unchanged.

- **Tweaking TOML configs (no Revise needed)** -- configs are data, re-read on
  every `main()` call:
  ```julia
  julia> import Pkg; Pkg.activate("D:/github/SCQ.jl"); using SCQ
  julia> include("studies/transmon_spectrum/run.jl")   # first call compiles
  julia> @time main("D:/cases/my_case")   # edit task_config.toml; rerun = instant
  ```
- **Editing Julia code (Revise)** -- `julia -i dev/repl.jl`, then
  `includet("studies/.../run.jl"); main(case)`; edits to `workflow.jl` / `src/`
  hot-reload, no restart. (If a `workflow.jl` edit does not reload, `includet`
  that file directly.) Revise is a dev tool that lives in your default global
  env, NOT `Project.toml`: install once with
  `julia -e 'using Pkg; Pkg.activate(); Pkg.add("Revise")'`.
- **One-shot throwaway run** -- `julia -O0 --compile=min studies/.../run.jl <case>`
  compiles fastest (slower runtime, irrelevant when the sim is tiny). No setup.

---

## 5. Module Summary

### `Transmon.jl`
- **Structs:** `TransmonPhyParams` (Ec, Ej, ng), `TransmonSimParams` (n_charge_cut, n_energy_cut)
- **Key functions:**
  - `build_transmon_hamiltonian(phys, sim)` → H, n_charge, cos_phi (auto-selects charge or energy basis)
  - `transmon_approx(Ej, Ec)` → (ω_q, α) Duffing approximation
  - `Ej_eff(Ej_max, flux_ratio, d)` → effective Josephson energy under flux

### `bare/Resonator.jl`
- **Struct:** `ResonatorPhyParams` (omega, kappa_i). The intrinsic internal
  loss `kappa_i` is a property of the resonator itself. The external coupling
  rate `kappa_c` lives on the `ResonatorWaveguide` composite, since it
  originates from the resonator–environment coupling.
- **Note:** Drive-amplitude / photon-number helpers (`amp_func`,
  `photon_to_resonator_drive_amp`, `resonator_drive_amp_to_photon`) and the
  intracavity-field functions live in `composite/ResonatorWaveguide.jl`.

### `bare/Qubit.jl`
- **Struct:** `QubitPhyParams` (omega, gamma) — a two-level ("dim = 2") system:
  resonator-like, but truncated to 2 levels. `omega` is the qubit frequency,
  `gamma` the T1 (energy-relaxation) loss rate. dim is intentionally absent (a
  qubit is definitionally 2-level), so consumers always build it at dim 2 — e.g.
  `switched_transfer`.

### `composite/TransmonResonator.jl`
- **Struct:** `TransmonResonatorPhyParams` (g, X_eff) — composite component describing the transmon–resonator link. `X_eff` is the effective dispersive shift χ (GHz), used by readout routines to obtain conditional |g⟩/|e⟩ responses by shifting the drive frequency by ∓X_eff.

### `bare/Driving.jl`
- **Structs:**
  - `DrivingPhyParams` (omega_d, amplitude) — base drive.
  - `PulseShapeParams` (pulse_shape, phase_correction, time, ti, Du, first_step_Du, third_step_Du, samples_per_ns) — pulse-shape envelope. Accepts `String` or `Symbol` for `pulse_shape` (TOML-friendly).

### `composite/ResonatorWaveguide.jl`
- **Struct:** `ResonatorWaveguidePhyParams` (kappa_c) — composite component
  describing the resonator ↔ environment (waveguide) coupling. Only the
  external coupling rate `kappa_c` lives here; the intrinsic loss `kappa_i`
  stays on `ResonatorPhyParams`. Built from a `[interactions.*]` block with
  `type = "waveguide"` and a single `target = "<resonator_name>"` in the
  device TOML.
- **Key functions:**
  - `amp_func(wg, drive, t)` — amplitude with exponential ramp-up.
  - `photon_to_resonator_drive_amp(n, wg)` / `resonator_drive_amp_to_photon(wg, drive)`.
  - `coherent_resonator_field(res, wg, drive, t, a_0=0.0)` — closed-form α(t)
    for constant drive (SCQ.jl direct-drive convention
    `ȧ = -i Δ a - (κ_c/2) a - i ε`).
  - `shaped_readout_field(res, wg, drive, pulse)` — single-trajectory
    intracavity α/n for `:Square`/`:TwoStep`/`:ThreeStep` pulses with optional
    amplitude+phase correction. Returns `(t, a, n, pulse_timeamp, ti, tf)`.
    With `pulse.pulse_shape = :Square`, reproduces `coherent_resonator_field`
    exactly. For conditional `|g⟩`/`|e⟩` responses in a dispersive setup,
    call twice with `omega_d` shifted by `±χ`.
  - `make_alpha_interp(ts, as)` / `make_alpha_interp(L)` — wrap a discretely
    sampled trajectory (e.g. the NamedTuple from `shaped_readout_field`) into
    a linear-interpolation closure `alpha(t)` suitable for
    `lab_frame_simulation` / `rwa_simulation`. Endpoints are clamped.

### `QR_coupling/Semiclassical.jl`
- **No struct** — uses `TransmonResonatorPhyParams`, `DrivingPhyParams`, `ResonatorPhyParams` from component modules.
- **Key functions:**
  - `lab_frame_simulation(H, charge_op, ψ₀, t_list, coupling, drive, alpha_func)` → time-dependent Schrödinger evolution
  - `rwa_simulation(H, charge_op, ψ₀, t_list, coupling, drive, alpha_func)` → RWA evolution
  - `analyze_adiabatic_evolution(sol, H, H_drive, coupling, drive, alpha_func)` → dressed-state population tracking
  - `get_RWA_dressed_states(...)` → instantaneous eigenstates with adiabatic sorting

### `Floquet.jl`
- **Structs:** `FloquetPhyParams` (omega_d, amp_d), `FloquetSimParams` (M_floquet)
- **Key functions:**
  - `build_floquet_hamiltonian(H, n_charge, phys, sim)` → extended Floquet matrix
  - `bare_floquet_mapping(...)` → bare → Floquet state mapping
  - `track_eigenvalues(...)` → quasienergy vs drive amplitude with adiabatic tracking

### `DuffingOscillator.jl`
- `build_duffing_hamiltonian(ω_q, α, n_levels)` → Kerr-nonlinear oscillator H

### `ParametricDrive.jl`
- Flux-modulated transmon: `flux_pulse`, `generate_wq_t`, `analyze_modulation_spectrum` (FFT)
- Full and effective (Bessel-function) parametric simulations

### `SimulationConfig.jl` (module)
- **Zero dependencies** on physics modules — only uses `TOML` stdlib.
- Returns **`NamedTuple`s**, not typed structs. No unit conversion.
- **Key functions:**
  - `load_device_config(file)` → NamedTuple with `components`, `interactions`, `drives`
  - `load_eigenstate_config(device, task)` → single-component task config (`active_component`)
  - `load_qr_coupling_config(device, task)` → undriven qubit-resonator coupling (qubit, resonator, coupling)
  - `load_qq_coupling_config(device, task)` → undriven qubit-qubit coupling (qubit1, qubit2, coupling)
  - `load_coupled_dynamics_config(device, task)` → open-system network dynamics (qubits, resonator, couplings, schedule, time, initial)
  - `load_tuned_dynamics_config(device, task)` → open-system network dynamics: constant couplings + time-dependent qubit eigenfrequencies (qubits, resonator, couplings, frequency (step|sine), time, initial)
  - `load_mist_config(device, task)` → unified MIST task config (qubit, resonator, coupling, drive, waveguide, floquet, pulse?, time, sweep)
  - `load_readout_config(device, task)` → readout task config (resonator, drive, `pulse` flat NamedTuple ready to splat into `PulseShapeParams`, `readout` for any remaining physics scalars). The `[readout]` section is **optional**: when absent, both `pulse` and `readout` are `nothing`.
  - `load_parametric_config(device, task)` → parametric / flux-modulation task config
  - `load_parametric_2q1c_config(device, task)` → parametric 2-qubit + 1-coupler transfer task (Duffing q1/q2/coupler, g_const exchange couplings, ideal-sine or flux coupler modulation, optional omega_m / A_m / omega_flux sweep)
  - `expand_sweep(sweep)` — materialize a `cfg.sweep` NamedTuple into explicit points
  - `print_device_config(cfg)` — pretty-print device config
  - `list_configs(dir)` — list `.toml` files
- **Converting to physics structs** — done in notebook code via Julia splatting:
  ```julia
  cfg = load_eigenstate_config(joinpath(ROOT, "devices_config", "paper_q1.toml"),
                               joinpath(@__DIR__, "task_config", "APS_single_transmon.toml"))
  params = TransmonPhyParams(; cfg.component.physicsParams...)
  sim    = TransmonSimParams(; cfg.component.simParams...)
  ```
  All examples below assume the standard notebook setup cell (see §4.3) has run:
  `import Pkg; ROOT = dirname(Base.current_project(@__DIR__)); Pkg.activate(ROOT); using SCQ`.
- **Minimal usage (transmon-only):**
  ```julia
  using SCQ   # re-exports Transmon, SimulationConfig, ...
  cfg = load_eigenstate_config(joinpath(ROOT, "devices_config", "paper_q1.toml"),
                               joinpath(@__DIR__, "task_config", "APS_single_transmon.toml"))
  t_params = TransmonPhyParams(; cfg.component.physicsParams...)
  ```
- **Full usage (MIST simulation):**
  ```julia
  using SCQ   # re-exports Transmon, Resonator, TransmonResonator, Driving, MISTSemiclassical,
              #            MISTStorage, MISTOrchestrator, Floquet, SimulationConfig
  cfg = load_mist_config(joinpath(ROOT, "devices_config", "paper_q1.toml"),
                         joinpath(ROOT, "studies", "mist", "task_config_example", "paper_q1_v2_example.toml"))
  print_device_config(load_device_config(joinpath(ROOT, "devices_config", "paper_q1.toml")))
  t_params  = TransmonPhyParams(; cfg.qubit.physicsParams...)
  res       = ResonatorPhyParams(; cfg.resonator.physicsParams...)
  coupling  = TransmonResonatorPhyParams(; cfg.coupling.physicsParams...)
  drive     = DrivingPhyParams(; cfg.drive.physicsParams...)
  cfg.floquet.method        # "propagator" or "Shirley"
  cfg.floquet.charge_amp_step
  cfg.sweep.mode            # "grid" or "list"
  # The MIST WORKFLOW (run_mist_task etc.) is NOT in the package; it lives in the
  # study folder. Load it locally, then run:
  #   include("studies/mist/workflow.jl"); using .MISTOrchestrator
  #   run_mist_task(cfg; data_root, device_name, task_name, verbose=true)
  ```
- **Readout pulse-shaping usage:**
  ```julia
  using SCQ   # re-exports Resonator, Driving, ResonatorWaveguide, SimulationConfig, ...
  cfg   = load_readout_config(joinpath(ROOT, "devices_config", "paper_q1.toml"),
                              joinpath(@__DIR__, "task_config", "readout_pulse_shaping.toml"))
  res   = ResonatorPhyParams(;          cfg.resonator.physicsParams...)
  wg    = ResonatorWaveguidePhyParams(; cfg.waveguide.physicsParams...)
  drive = DrivingPhyParams(;            cfg.drive.physicsParams...)
  pulse = PulseShapeParams(;            cfg.pulse...)
  L     = shaped_readout_field(res, wg, drive, pulse)
  ```

### `QR_coupling/MISTStorage.jl` (module `MISTStorage`)
- Persistence layer for the MIST pipeline. Paths, hashing, HDF5 I/O, overwrite preflight.
- **Key functions:** `task_paths`, `point_paths`, `grid_point_h5`, `point_label`,
  `params_hash`, `write_floquet`/`read_floquet`, `write_evolution`/`read_evolution`,
  `write_populations`/`read_populations`, `write_grid_summary`/`read_grid_summary`,
  `write_meta`, `overwrite_preflight!`, `inspect_artifact`.
- The `params_hash` lives as an HDF5 attribute (not in the filename) so filenames stay stable.

### `studies/mist/workflow.jl` (module `MISTOrchestrator`) — STUDY WORKFLOW, not in the package
- Lives in the MIST study folder, not `src/` (CONVENTIONS.md promotion rule). Built on `using SCQ`;
  loaded by the study entry via `include("workflow.jl"); using .MISTOrchestrator`.
- Drives the two-phase MIST pipeline (see `studies/mist/WORKFLOW.md` for the full spec).
- **Phases:** `compute_floquet_basis(cfg; …)` (Stage A: per-`n_g` Floquet
  eigenvalues + tracked modes → `floquet.h5`) and `run_projection_sweep(cfg; …)`
  (Stage B: per-point `evolution.h5`, `populations.h5`, grid `summary.h5`).
- **Entry point:** `run_mist_task(cfg; data_root, device_name, task_name, verbose)`
  chains both, returns `(; floquet_basis, sweep_result, paths)`.
- **Helpers:** `build_physics`, `max_drive_amp_for_sweep`,
  `charge_amp_grid_for_sweep`, `charge_amp_grid_for_point`, `mist_params_hash`,
  `floquet_params_hash[_grid]`.
- Two-hash caching: narrow `floquet_params_hash` (Floquet-relevant inputs only)
  vs broad `mist_params_hash` (full `cfg`), so Stage-B edits do not invalidate
  the expensive Floquet diagonalisation.

---

## 6. Physics Quick Reference

| Symbol | Meaning | Typical Value |
|--------|---------|---------------|
| $E_C$ | Charging energy | ~0.2 GHz |
| $E_J$ | Josephson energy | ~6.7 GHz |
| $E_J/E_C$ | Transmon ratio | ~30–50 (transmon regime) |
| $n_g$ | Offset charge | 0–0.5 |
| $\omega_r$ | Resonator frequency | ~4.9–7 GHz |
| $\omega_d$ | Drive frequency | ≈ $\omega_r$ |
| $g$ | Qubit–resonator coupling | ~20–50 MHz |
| $\kappa$ | Resonator decay rate | ~0.1–1 MHz |
| $\alpha$ | Anharmonicity | ≈ $-E_C$ |

**Transmon Hamiltonian (charge basis):**
$$H = 4E_C(\hat{n} - n_g)^2 - E_J\cos\hat{\varphi}$$

**Duffing approximation (transmon regime):**
$$H \approx \omega_q \hat{a}^\dagger\hat{a} + \frac{\alpha}{2}\hat{a}^\dagger\hat{a}^\dagger\hat{a}\hat{a}, \quad \omega_q = \sqrt{8E_JE_C} - E_C$$

---

## 7. How to Help Me

When I ask you to work on this project:
1. **Read this file first** to understand the project.
2. **Follow the conventions** above (units, struct style, module organization, config-driven workflow).
3. **Use QuantumToolbox.jl API** — `Qobj`, `sesolve`/`mesolve`, `QobjEvo` for time-dependent Hamiltonians, `tensor` for composite systems, `basis`/`destroy`/`qeye` for operators.
4. **Plotting with CairoMakie** — use `Figure`, `Axis`, `lines!`, `heatmap!`, etc.
5. **Notebooks are the user interface** — code should be importable by notebooks via `include` + `using`.
6. When creating new simulations, prefer the **config-driven pattern**: load parameters from TOML → build system → simulate → save results → plot.
