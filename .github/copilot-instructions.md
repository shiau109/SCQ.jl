# AI Context — SCQ.jl

> **Purpose:** This file gives AI assistants the project context so you don't have to re-explain every session. Read this first before doing any work.

---

## 1. Project Overview

**SCQ.jl** (Superconducting Circuit Quantum) is a Julia-based simulation toolkit for **transmon qubits** and **circuit QED** systems. The author is a PhD student in quantum computing / superconducting qubit physics.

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
SCQ.jl/
├── .github/
│   └── copilot-instructions.md  ← This file
├── MIST_Model.jl                ← Standalone MIST model (legacy/prototype)
│
├── module/                      ← Core physics modules
│   ├── SimulationConfig.jl      ← TOML config loader (zero physics deps)
│   ├── components/              ← Component parameter structs
│   │   ├── Transmon.jl          ← Transmon Hamiltonian (charge & energy basis)
│   │   ├── Resonator.jl         ← Resonator + coherent field dynamics
│   │   ├── Coupling.jl          ← Coupling parameter struct
│   │   ├── Driving.jl           ← Driving field parameter struct
│   │   └── DuffingOscillator.jl ← Duffing (Fock-basis) transmon approximation
│   └── simulations/             ← Simulation method modules
│       ├── QR_coupling/         ← Qubit–resonator coupling simulations
│       │   └── Semiclassical.jl ← MIST semiclassical simulation & analysis
│       ├── Floquet.jl           ← Floquet–Fourier Hamiltonian & eigenvalue tracking
│       └── ParametricDrive.jl   ← Parametric / flux-modulated drives
│
├── devices_config/              ← Device TOML files (physical models)
│   ├── new_device.toml          ← Example device config
│   └── *.toml
│
├── single_transmon/             ← Single-transmon notebooks & tasks
│   ├── task_config/
│   │   └── eigenstate.toml
│   └── *.ipynb
│
├── MIST/                        ← MIST-specific notebooks & tasks
│   ├── task_config/
│   │   ├── Floquet_spectrum.toml
│   │   └── semiclassical_time_dep.toml
│   └── *.ipynb
│
├── data/                        ← Precomputed sweep results (.h5)
├── tmp/                         ← Temporary/scratch files (IGNORE)
└── *.ipynb                      ← Top-level experiment notebooks
```

> **Note:** The `tmp/` folder contains temporary scratch files. Ignore all files in `tmp/` — do not read, modify, or reference them.

---

## 4. Key Design Conventions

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
- Modules are organized by physics domain (one file per module under `module/`).
- Modules are loaded via `include("module/Foo.jl"); using .Foo` in notebooks.
- Prefer sparse matrices (`spdiagm`, `sparse`) for Hamiltonians; dense `eigen` is fine for small truncated systems.
- `Qobj` wrapping: wrap final Hamiltonians/operators in `Qobj(...)` for QuantumToolbox compatibility.

### 4.5 Config Architecture: Device + Task Separation
> **Two-file configuration system: Device defines the physical model, Task defines the simulation method.**

#### Device Config (`devices_config/*.toml`)
Describes the physical system — components, interactions, drives:
```toml
[components.qubit1]
type = "transmon"
  [components.qubit1.physicsParams]
  Ec = 0.195
  Ej = 6.9225
  ng = 0.0
  [components.qubit1.simParams]
  n_charge_cut = 30
  n_energy_cut = 6

[components.res1]
type = "resonator"
  [components.res1.physicsParams]
  omega = 6.0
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

Each component's `type` field maps to a struct in `module/components/`:
- `"transmon"` → `TransmonPhyParams` + `TransmonSimParams`
- `"resonator"` → `ResonatorPhyParams`
- `"coupling"` → `CouplingPhyParams`
- `"driving"` → `DrivingPhyParams`

#### Task Config (`*/task_config/*.toml`)
Specifies simulation method parameters and which device components to use.

**Single-component tasks** (e.g., eigenstate) use `active_component`:
```toml
[target]
active_component = "qubit1"
```

**MIST tasks** use a unified config covering Shirley & propagator methods, spectrum & time-dep sims, with/without sweep:
```toml
[metadata]
experiment_name = "propagator_spectrum"

[target]
qubit_name = "qubit1"
resonator_name = "res1"
coupling_name = "q1_r1_coupling"
drive_name = "res1_microwave"

[MIST]
method = "propagator"       # "propagator" or "Shirley"
coeff_step = 0.0628          # Amplitude sweep step (GHz)
reference = "adiabatic"      # "adiabatic" or "bare"

[MIST.Shirley]
M_replicas = 12              # Only needed when method = "Shirley"

[MIST.propagator]
n_steps = 1000               # Only needed when method = "propagator"

[time]                        # Optional — needed for time-dependent sims
stop_time = 4000
period_multiplier = 50

[sweep]                       # Optional — if absent, single-point run
ng_length = 92
A_length = 20
photon_max = 1000
```

#### Config Loader Architecture
- `SimulationConfig.jl` has **zero** physics module dependencies (only `TOML` stdlib).
- `load_device_config(path)` — generic device parser, returns nested NamedTuples.
- **Task-specific loaders** combine device + task config, extracting only relevant components:
  - `load_eigenstate_config(device_path, task_path)` — single component
  - `load_mist_config(device_path, task_path)` — unified MIST loader (qubit, resonator, coupling, drive, mist, time?, sweep?)
- Each returns a NamedTuple. No unit conversion. Optional sections are `nothing` when absent.

#### Notebook Usage Pattern
```julia
include("module/components/Transmon.jl")
include("module/SimulationConfig.jl")
using .Transmon, .SimulationConfig

cfg = load_eigenstate_config("devices_config/new_device.toml", "single_transmon/task_config/eigenstate.toml")
t_params = TransmonPhyParams(; cfg.component.physicsParams...)
t_sim    = TransmonSimParams(; cfg.component.simParams...)
```

```julia
cfg = load_mist_config("devices_config/new_device.toml", "MIST/task_config/new_merge_task.toml")
t_params  = TransmonPhyParams(; cfg.qubit.physicsParams...)
t_sim     = TransmonSimParams(; cfg.qubit.simParams...)
res       = ResonatorPhyParams(; cfg.resonator.physicsParams...)
coupling  = CouplingPhyParams(; cfg.coupling.physicsParams...)
drive     = DrivingPhyParams(; cfg.drive.physicsParams...)
cfg.mist.method       # "propagator" or "Shirley"
cfg.mist.coeff_step   # amplitude sweep step
cfg.time              # NamedTuple or nothing
cfg.sweep             # NamedTuple or nothing
```

### 4.4 Typical TOML Config Structure

See **§4.5** for the Device + Task config format and examples.

---

## 5. Module Summary

### `Transmon.jl`
- **Structs:** `TransmonPhyParams` (Ec, Ej, ng), `TransmonSimParams` (n_charge_cut, n_energy_cut)
- **Key functions:**
  - `build_transmon_hamiltonian(phys, sim)` → H, n_charge, cos_phi (auto-selects charge or energy basis)
  - `transmon_approx(Ej, Ec)` → (ω_q, α) Duffing approximation
  - `Ej_eff(Ej_max, flux_ratio, d)` → effective Josephson energy under flux

### `Resonator.jl`
- **Struct:** `ResonatorPhyParams` (omega, kappa_c)
- **Key functions:**
  - `coherent_resonator_field(res, drive, t, a_0)` → α(t) classical field evolution
  - `photon_to_resonator_drive_amp(n, res)` / `resonator_drive_amp_to_photon(res, drive)`
  - `amp_func(res, drive, t)` → amplitude with exponential ramp-up
- **Note:** `DrivingPhyParams` is defined in `Driving.jl` and imported here.

### `Coupling.jl`
- **Struct:** `CouplingPhyParams` (g)

### `Driving.jl`
- **Struct:** `DrivingPhyParams` (omega_d, amplitude)

### `QR_coupling/Semiclassical.jl`
- **No struct** — uses `CouplingPhyParams`, `DrivingPhyParams`, `ResonatorPhyParams` from component modules.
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
  - `load_eigenstate_config(device, task)` → single-component task config
  - `load_mist_config(device, task)` → unified MIST task config (qubit, resonator, coupling, drive, mist, time?, sweep?)
  - `print_device_config(cfg)` — pretty-print device config
  - `list_configs(dir)` — list `.toml` files
- **Converting to physics structs** — done in notebook code via Julia splatting:
  ```julia
  cfg = load_eigenstate_config("devices_config/new_device.toml", "single_transmon/task_config/eigenstate.toml")
  params = TransmonPhyParams(; cfg.component.physicsParams...)
  sim    = TransmonSimParams(; cfg.component.simParams...)
  ```
- **Minimal usage (transmon-only):**
  ```julia
  include("module/components/Transmon.jl")
  include("module/SimulationConfig.jl")
  using .Transmon, .SimulationConfig

  cfg = load_eigenstate_config("devices_config/new_device.toml", "single_transmon/task_config/eigenstate.toml")
  t_params = TransmonPhyParams(; cfg.component.physicsParams...)
  ```
- **Full usage (MIST simulation):**
  ```julia
  include("module/components/Transmon.jl")
  include("module/components/Resonator.jl")
  include("module/components/Coupling.jl")
  include("module/components/Driving.jl")
  include("module/simulations/QR_coupling/Semiclassical.jl")
  include("module/SimulationConfig.jl")
  using .Transmon, .Resonator, .Coupling, .Driving, .MISTSemiclassical, .SimulationConfig

  cfg = load_mist_config("devices_config/new_device.toml", "MIST/task_config/new_merge_task.toml")
  print_device_config(load_device_config("devices_config/new_device.toml"))
  t_params  = TransmonPhyParams(; cfg.qubit.physicsParams...)
  res       = ResonatorPhyParams(; cfg.resonator.physicsParams...)
  coupling  = CouplingPhyParams(; cfg.coupling.physicsParams...)
  drive     = DrivingPhyParams(; cfg.drive.physicsParams...)
  cfg.mist.method       # "propagator" or "Shirley"
  cfg.mist.coeff_step   # amplitude sweep step
  ```

### `MIST_Model.jl` (standalone, legacy)
- Prototype of the MIST semiclassical model before modularization
- Fan diagrams (D3, D5 approximations), time-dependent `sesolve`, dressed-state projection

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
