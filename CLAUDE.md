# AI Context — SCQ.jl

> **Purpose:** This file gives AI assistants the project context so you don't have to re-explain every session. Read this first before doing any work.

---

## 1. Project Overview

**SCQ.jl** (Superconducting Circuit Quantum) is a Julia-based simulation toolkit for **transmon qubits** and **circuit QED** systems. The author is a PhD student in quantum computing / superconducting qubit physics.

> Cross-repo terminology (Experiment / probe / estimator / **model**) is defined in SCQO's `CLAUDE.md` → Terminology (SCQO lives on the lab server RCCI_2F, `~/dev/SCQO`, not on this PC). SCQ.jl is the **simulation / model** side: it builds the physics **models** that scqat's estimators fit and that a simulated probe runs forward.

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
├── src/                             ← The SCQ package source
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
│   │       ├── ResonatorWaveguide.jl ← coherent_resonator_field, shaped_readout_field
│   │       └── ExchangeCoupling.jl   ← Transverse / XY exchange coupling (qubit-qubit links)
│   └── simulations/                 ← Problem solvers (use components + math tools)
│       ├── QR_coupling/             ← Qubit–resonator coupling simulations
│       │   ├── Semiclassical.jl     ← MIST semiclassical simulation & analysis
│       │   └── MISTStorage.jl       ← Paths, hashing, HDF5 I/O, overwrite preflight
│       ├── Floquet.jl               ← Floquet–Fourier Hamiltonian & eigenvalue tracking
│       └── ParametricDrive.jl       ← Parametric / flux-modulated drives
│
├── devices_config/              ← Device TOML files (physical models)
│   ├── paper_q1.toml            ← Paper qubit 1 (qubit1 + res1 + coupling + drive)
│   ├── paper_q2.toml
│   ├── flux_transmon.toml
│   ├── two_transmon.toml
│   ├── two_qubit_one_coupler.toml
│   ├── three_transmon_resonator.toml
│   ├── three_transmon_resonator_detuned.toml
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
│   ├── tuned_transfer/          ← constant couplings + time-dependent qubit eigenfrequencies, transfer (inverse of switched_transfer; open-system)
│   ├── parametric_drive/        ← parametric (flux-modulation) sim + sweep (flux-driven qubit+resonator)
│   ├── parametric_2Q1C/         ← two data qubits + tunable coupler, parametric-modulation transfer (Duffing q1+q2+coupler, g_const exchange couplings)
│   ├── readout_pulse_shaping/   ← shaped intracavity field Square/TwoStep/ThreeStep (driven resonator+waveguide)
│   ├── floquet_hybridization/   ← driven-transmon Floquet spectrum + hybridization Theta of |0>,|1> vs drive amp (mist Stage A only, no sesolve)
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
- **The repo root is the `SCQ` Julia package.** Submodules are included and `@reexport`ed by `src/SCQ.jl`, so notebooks load everything with a single `using SCQ` — no `include("...jl")` / `using .Foo` relative paths. Inside `src/`, a submodule references a sibling via `using ..Sibling` (e.g. `ParametricDrive` uses `..Transmon`); `src/SCQ.jl` includes them in dependency order (bare → composite → SimulationConfig → simulations), ending at `MISTStorage`. The MIST orchestration workflow is NOT included by the package — it lives in `studies/mist/workflow.jl` (see §5).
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

Three top-level table families — `[components.*]`, `[interactions.*]`,
`[drives.*]` — each entry a named block with a `type` field (mapped to a struct
below) and a nested `[...physicsParams]`. Interactions/drives reference
components by name via `target` (or `target_1` / `target_2` for a coupling).
Canonical file: `devices_config/paper_q1.toml`.
```toml
[components.qubit1]
type = "transmon"
  [components.qubit1.physicsParams]              # Ec, Ej, ng (GHz)

[interactions.q1_r1_coupling]
type = "coupling"
target_1 = "qubit1"
target_2 = "res1"
  [interactions.q1_r1_coupling.physicsParams]    # g (GHz)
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
`[sweep]`). See `studies/mist/WORKFLOW.md` for the authoritative description;
canonical file: `studies/mist/task_config_example/paper_q1_v2_example.toml`.
Sections and the non-obvious keys:
- `[metadata]` `experiment_name`; `[target]` names the qubit / resonator /
  coupling / drive components; `[simParams.<qubit>]` carries `n_charge_cut` /
  `n_energy_cut`.
- `[floquet]` (Stage A, required): `method = "propagator" | "Shirley"`
  (`M_replicas` Shirley-only; `n_steps` is parsed and hashed but unused -- the
  propagator integrates one period with adaptive `sesolve`); `reference =
  "adiabatic" | "bare"`; `charge_amp_step` (GHz).
- `[pulse]` (Stage B, optional — drop the whole block to fall back to a constant
  cavity drive). GOTCHA: the shape key here is `shape`, not `pulse_shape`
  (`"Square" | "TwoStep" | "ThreeStep"`), with a nested `[pulse.timing]`.
- `[photon]` (Stage B, optional, mutually exclusive with `[pulse]`): give
  n(t) directly instead of solving it from the drive. `shape = "Square"`
  (only), flat `ti` / `Du` (ns), optional `rise` (ns, linear ramp of n(t)
  per edge, default 0 = instantaneous) or `slope` (photons/ns, ramp time
  `n_photon / slope` per point; not both); window = `[time].stop_time`. The second
  sweep axis then becomes `n_photon` (plateau photon number) instead of
  `transmission_amp` — `cfg.sweep.level_key` says which; storage names
  follow it (`*_n_<…>` folders, `n_photon` attrs, `n_photon_axis`).
- `[time]` (required): `stop_time`, `period_multiplier` (positive integer:
  samples fall on whole drive periods, where the Floquet projection is valid).
- `[sweep]` (required): `mode = "grid" | "list"`, `overwrite_policy = "ask" |
  "skip" | "force"`. Grid axes are `{ min, max, length }` tables under
  `[sweep.grid]`; list points are `[[sweep.list]]` entries.

**Readout tasks** target a resonator + readout drive and define a pulse
envelope. Sections: `[target]` (`resonator_name`, `drive_name`) and an
**optional** `[readout]` block — here the shape key IS `pulse_shape`
(`"Square" | "TwoStep" | "ThreeStep"`) plus `phase_correction`, with a nested
`[readout.timing]` (`time`, `ti`, `Du`, `first_step_Du`, `third_step_Du`,
`samples_per_ns`; all ns). Canonical file lives in the study's `task_config/`.
`load_readout_config` flattens `[readout]` + `[readout.timing]` into a single
`pulse` NamedTuple ready to splat into `PulseShapeParams`, and exposes any
remaining readout-physics scalars as `cfg.readout` (may be empty). If the
task TOML has no `[readout]` section, both `cfg.pulse` and `cfg.readout` are
`nothing` — callers branch on this to fall back to a constant
`coherent_resonator_field` drive.

#### Config Loader Architecture
`SimulationConfig.jl` has **zero** physics-module dependencies (only `TOML`
stdlib). `load_device_config(path)` is the generic device parser; task-specific
`load_*_config(device_path, task_path)` loaders combine device + task config and
extract only the relevant components. Each returns a NamedTuple — no unit
conversion; optional sections are `nothing` when absent. The full loader list
(signatures + per-loader component sets) is indexed in §5 (`SimulationConfig.jl`).

#### Notebook Usage Pattern
Run the standard setup cell (§4.3), then load a config and splat each
`physicsParams` NamedTuple into its struct:
```julia
cfg = load_eigenstate_config(joinpath(ROOT, "devices_config", "paper_q1.toml"),
                             joinpath(@__DIR__, "task_config", "APS_single_transmon.toml"))
t_params = TransmonPhyParams(; cfg.component.physicsParams...)
t_sim    = TransmonSimParams(; cfg.component.simParams...)
```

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
  julia> import Pkg; Pkg.activate("D:/project/scq_knowledge/SCQ.jl"); using SCQ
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
  - `amp_func(wg, drive, t; kappa_i=0)` — amplitude with exponential ramp-up.
  - `photon_to_resonator_drive_amp(n, wg; kappa_i=0)` /
    `resonator_drive_amp_to_photon(wg, drive; kappa_i=0)`. All three assume a
    resonant drive and decay at `κ_c + kappa_i`: pass `kappa_i = res.kappa_i`
    when it is nonzero, or they disagree with the two field functions below.
  - `coherent_resonator_field(res, wg, drive, t, a_0=0.0)` — closed-form α(t)
    for constant drive (SCQ.jl direct-drive convention
    `ȧ = -i Δ a - (κ/2) a - i ε`, total `κ = κ_c + κ_i`, same as
    `shaped_readout_field`).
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

### `composite/ExchangeCoupling.jl`
- **Struct:** `ExchangeCouplingPhyParams` (g) — composite component describing a
  transverse / XY (exchange) coupling between two systems: `H_int =
  g(sigma+_1 sigma-_2 + sigma-_1 sigma+_2) = (g/2)(X1 X2 + Y1 Y2)` (ladder form
  `g(a1' a2 + a1 a2')`). Used for qubit-qubit links; the device `type` is
  `"exchange_coupling"`. Works for a multilevel transmon or a 2-level qubit.
- **Key function:** `exchange_coupling_op(op1, op2)` → `op1' op2 + op1 op2'`
  (caller embeds `op1`, `op2` — the lowering operators — into the joint space;
  multiply by `g` for the full `H_int`).

### `QR_coupling/Semiclassical.jl`
- Module `MISTSemiclassical`; no struct.
- **Key functions:**
  - `lab_frame_simulation(H, charge_op, ψ₀, t_list, omega_d, charge_drive_amp; tstops)`
    → lab-frame `sesolve` under `H + A_q(t) cos(omega_d t) charge_op`, where
    `charge_drive_amp = t -> 2 g |alpha(t)|` (the phase of alpha is not used)
  - `analyze_floquet_evolution(sol, tracked_modes, amp_d_grid, charge_drive_amp)`
    → populations of the tracked Floquet modes at the amp-grid point nearest
    `A_q(t)`; valid at whole drive periods (the modes are those of U(T, 0))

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
  - `load_floquet_hybridization_config(device, task)` → floquet_hybridization task config (qubit, drive, floquet with charge_amp_max, optional sweep axes `n_g` + `ej_ec_ratio`; each accepts scalar / array / {min,max,length})
  - `load_readout_config(device, task)` → readout task config (resonator, drive, `pulse` flat NamedTuple ready to splat into `PulseShapeParams`, `readout` for any remaining physics scalars). The `[readout]` section is **optional**: when absent, both `pulse` and `readout` are `nothing`.
  - `load_parametric_config(device, task)` → parametric / flux-modulation task config
  - `load_parametric_2q1c_config(device, task)` → parametric 2-qubit + 1-coupler transfer task (Duffing q1/q2/coupler, g_const exchange couplings, ideal-sine or flux coupler modulation, optional omega_m / A_m / omega_flux sweep)
  - `expand_sweep(sweep)` — materialize a `cfg.sweep` NamedTuple into explicit points
  - `print_device_config(cfg)` — pretty-print device config
  - `list_configs(dir)` — list `.toml` files
- **Usage:** load a config, then splat each returned `physicsParams` NamedTuple
  into its struct — e.g. `TransmonPhyParams(; cfg.qubit.physicsParams...)`,
  `ResonatorPhyParams(; cfg.resonator.physicsParams...)`,
  `PulseShapeParams(; cfg.pulse...)`. See §4.5 for the canonical notebook example.
  For MIST, `run_mist_task` is NOT in the package — load the study workflow
  locally (`include("studies/mist/workflow.jl"); using .MISTOrchestrator`).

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
