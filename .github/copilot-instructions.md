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
├── AI_CONTEXT.md              ← This file
├── MIST_Model.jl              ← Standalone MIST model (legacy/prototype)
│
├── module/                    ← Core physics modules
│   ├── Transmon.jl            ← Transmon Hamiltonian (charge & energy basis)
│   ├── Resonator.jl           ← Resonator + coherent field dynamics
│   ├── DuffingOscillator.jl   ← Duffing (Fock-basis) transmon approximation
│   ├── MISTSemiclassical.jl   ← MIST semiclassical simulation & analysis
│   ├── Floquet.jl             ← Floquet–Fourier Hamiltonian & eigenvalue tracking
│   ├── ParametricDrive.jl     ← Parametric / flux-modulated drives
│   └── SimulationConfig.jl    ← TOML config loader (NamedTuples, zero physics deps)
│
├── MIST/                      ← MIST-specific notebooks & data
│   ├── config/                ← TOML parameter files for MIST runs
│   ├── data/                  ← Precomputed sweep results (.h5)
│   └── *.ipynb                ← MIST analysis notebooks
│
├── example/                   ← Example / paper-figure notebooks
├── *.ipynb                    ← Top-level experiment notebooks
└── *.toml                     ← Top-level config files
```

---

## 4. Key Design Conventions

### 4.1 Units
- **Config files (TOML):** all frequencies in **GHz**, times in **ns**.
- **Internal code:** frequencies are converted to **angular frequency** (multiply by 2π) when parsed by `SimulationConfig.load_config()`.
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

### 4.5 Config ↔ Physics Module Separation (Architecture Rule)
> **Parameter structs live in physics modules; the config loader has zero physics dependencies.**

- Each physics module (e.g. `Transmon.jl`) defines its own `@kwdef struct` (e.g. `TransmonPhyParams`).
  This keeps the struct co-located with the code that uses it — if you need the simulation, you need those parameters.
- `SimulationConfig.jl` only depends on `TOML` (stdlib). It parses `.toml` files and returns **`NamedTuple`s** — not typed structs.
- Conversion from NamedTuple → typed struct happens in notebook code via **splatting**:
  ```julia
  cfg = load_config("config/APS.toml")       # NamedTuple
  params = TransmonPhyParams(; cfg.transmon...)  # typed struct
  ```
- This means notebooks only need to `include` the physics modules they actually use.
  A transmon-only notebook doesn't pull in Resonator, MIST, or Floquet.
- **Never** add `import ..SomePhysicsModule` to `SimulationConfig.jl`.
- **Never** create separate config loaders per use case (e.g. no `TransmonConfig.jl`). One `SimulationConfig` handles all TOML files.

### 4.4 Typical TOML Config Structure
```toml
[transmon]
Ec = 0.202            # Charging energy (GHz)  → TransmonPhyParams
Ej = 6.721            # Josephson energy (GHz)
ng = 0.2              # Gate charge (dimensionless)

[transmon_sim]
n_charge_cut = 30     # Charge basis: -N to +N  → TransmonSimParams
n_energy_cut = 12     # Energy basis truncation (or "nothing")

[resonator]
omega_r = 4.91235     # Resonator frequency (GHz)  → ResonatorPhyParams
kappa_c = 0.0006      # Resonator decay rate (GHz)
g = 0.0235            # Qubit–resonator coupling (GHz)

[drive]
omega_d = 4.91225     # Drive frequency (GHz)  → DrivingPhyParams
amplitude = 0.0       # Drive amplitude (GHz)

[mist]
photon_max = 1000     # Max photon number for sweeps  → MISTSemiclassicalPhyParams

[floquet]
M_floquet = 20        # Floquet harmonics: -M to +M  → FloquetSimParams
coeff_step = 0.020    # Amplitude sweep step (GHz)   → FloquetSweepParams

[time]
stop_time = 4000      # Total simulation time (ns)  → TimeParams
period_multiplier = 50
```

Each `[section]` maps to a `cfg` field of the same name (NamedTuple or `nothing` if absent).
The `→` shows which physics-module struct the NamedTuple should be splatted into.
All frequency/energy fields are multiplied by 2π on load.

---

## 5. Module Summary

### `Transmon.jl`
- **Structs:** `TransmonPhyParams` (Ec, Ej, ng), `TransmonSimParams` (n_charge_cut, n_energy_cut)
- **Key functions:**
  - `build_transmon_hamiltonian(phys, sim)` → H, n_charge, cos_phi (auto-selects charge or energy basis)
  - `transmon_approx(Ej, Ec)` → (ω_q, α) Duffing approximation
  - `Ej_eff(Ej_max, flux_ratio, d)` → effective Josephson energy under flux

### `Resonator.jl`
- **Structs:** `ResonatorPhyParams` (omega_r, kappa_c, g), `DrivingPhyParams` (omega_d, amplitude)
- **Key functions:**
  - `coherent_resonator_field(res, drive, a_0, t)` → α(t) classical field evolution
  - `photon_to_resonator_drive_amp(n, res)` / `resonator_drive_amp_to_photon(res, drive)`

### `MISTSemiclassical.jl`
- **Struct:** `MISTSemiclassicalPhyParams` (g, omega_d, omega_r, photon_max)
- **Key functions:**
  - `lab_frame_simulation(...)` / `rwa_simulation(...)` → time-dependent Schrödinger evolution
  - `analyze_adiabatic_evolution(sol, ...)` → dressed-state population tracking
  - `get_RWA_dressed_states(...)` → instantaneous eigenstates with adiabatic sorting

### `Floquet.jl`
- **Structs:** `FloquetPhyParams` (omega_d, amp_d), `FloquetSimParams` (M_floquet)
- **Key functions:**
  - `build_floquet_hamiltonian(H, n_charge, phys, sim)` → extended Floquet matrix
  - `analyze_floquet_states(...)` → bare → Floquet state mapping
  - `track_eigenvalues(...)` → quasienergy vs drive amplitude with adiabatic tracking

### `DuffingOscillator.jl`
- `build_duffing_hamiltonian(ω_q, α, n_levels)` → Kerr-nonlinear oscillator H

### `ParametricDrive.jl`
- Flux-modulated transmon: `flux_pulse`, `generate_wq_t`, `analyze_modulation_spectrum` (FFT)
- Full and effective (Bessel-function) parametric simulations

### `SimulationConfig.jl` (module)
- **Zero dependencies** on physics modules — only uses `TOML` stdlib.
- Returns **`NamedTuple`s**, not typed structs. Each TOML `[section]` maps to a NamedTuple field. Missing sections are `nothing`.
- **Key functions:**
  - `load_config(file)` → NamedTuple (auto-converts GHz → angular freq ×2π)
  - `print_config(cfg)` — pretty-print with GHz conversion
  - `list_configs(dir)` — list `.toml` files
- **Converting to physics structs** — done in notebook code via Julia splatting:
  ```julia
  params = TransmonPhyParams(; cfg.transmon...)
  sim    = TransmonSimParams(; cfg.transmon_sim...)
  ```
- **Minimal usage (transmon-only):**
  ```julia
  include("module/Transmon.jl")
  include("module/SimulationConfig.jl")
  using .SimulationConfig

  cfg = load_config("config/single_transmon.toml")
  Ec = cfg.transmon.Ec   # use NamedTuple fields directly
  ```
- **Full usage (MIST simulation):**
  ```julia
  include("module/Transmon.jl")
  include("module/Resonator.jl")
  include("module/MISTSemiclassical.jl")
  include("module/Floquet.jl")
  include("module/SimulationConfig.jl")
  using .Transmon, .Resonator, .MISTSemiclassical, .Floquet, .SimulationConfig

  cfg = load_config("config/APS.toml")
  print_config(cfg)
  t_params = TransmonPhyParams(; cfg.transmon...)
  res      = ResonatorPhyParams(; cfg.resonator...)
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
