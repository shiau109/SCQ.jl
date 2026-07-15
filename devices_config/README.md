# Simulation Configuration System

This directory holds **device** TOML files describing the physical model of a
chip (qubits, resonators, couplings, drives). They are paired with **task**
TOML files (under each notebook folder's `task_config/`) that specify what
to simulate and the numerical truncations to use.

## Two-File Architecture

| File type | Lives in | Describes |
|-----------|----------|-----------|
| **Device** | `devices_config/*.toml` | Physical parameters: `Ec`, `Ej`, `omega`, `g`, `kappa`, `X_eff`, drive `amplitude`/`omega_d`. |
| **Task**   | `<area>/task_config/*.toml` | Which device components to use, simulation method (Floquet / MIST / readout), Hilbert-space truncations (`n_charge_cut`, `n_energy_cut`), sweep ranges, pulse shape. |

Truncations are **convergence knobs, not physics**, so they live in the task
file. The same physical device can be reused across tasks with different
cutoffs.

## Available Device Configs

- `paper_q1.toml` — Paper Q1 transmon + readout resonator + waveguide + drive.
- `two_transmon.toml` — Two coupled transmons (qubit1 + qubit2 + q1_q2 exchange coupling), for QQ/ZZ coupling studies.
- `three_transmon_resonator.toml` — Three 2-level qubits + one resonator, star-coupled at q2 (q1-q2, q2-q3 exchange; q2-r2 coupling), for coupled-network dynamics.
- `two_qubit_one_coupler.toml` — Two data qubits + one tunable coupler (3-level Duffing each; q1-c, q2-c, q1-q2 exchange with `g_const`), for the `parametric_2Q1C` study. Plain GHz (the study applies 2pi in code).

## Device TOML Layout

```toml
[components.qubit1]
type = "transmon"
  [components.qubit1.physicsParams]
  Ec = 1.260
  Ej = 42.49
  ng = 0.13

[components.res1]
type = "resonator"
  [components.res1.physicsParams]
  omega   = 30.864985
  kappa_i = 0.0

[interactions.q1_r1_coupling]
type = "coupling"
target_1 = "qubit1"
target_2 = "res1"
  [interactions.q1_r1_coupling.physicsParams]
  g     = 0.16584361
  X_eff = 0.00046244

[interactions.r1_waveguide]
type = "waveguide"
target = "res1"
  [interactions.r1_waveguide.physicsParams]
  kappa_c = 0.00246

[drives.res1_microwave]
type = "driving"
target = "res1"
  [drives.res1_microwave.physicsParams]
  amplitude = 0.06
  omega_d   = 30.864514
```

Top-level sections: `[components.*]`, `[interactions.*]`, `[drives.*]`. Each
entry has a `type` string and a `physicsParams` sub-table containing the
numbers. The `type` names which `*PhyParams` struct the component maps to; task
loaders select components by **name** (from the task `[target]`) and the
study/notebook code constructs the matching struct. (`type` itself is
descriptive metadata — only `print_device_config` reads it directly.)

### Usable `type` values

| Section | `type` | Maps to struct |
|---------|--------|----------------|
| `[components.*]`   | `transmon`  | `TransmonPhyParams` (+ `TransmonSimParams`) |
| `[components.*]`   | `qubit`     | `QubitPhyParams` (2-level; dim forced to 2) |
| `[components.*]`   | `resonator` | `ResonatorPhyParams` |
| `[interactions.*]` | `coupling`  | `TransmonResonatorPhyParams` (dispersive transmon-resonator; `g` + `X_eff`) |
| `[interactions.*]` | `exchange_coupling` | `ExchangeCouplingPhyParams` (transverse / XY exchange, `g`; qubit-qubit links) |
| `[interactions.*]` | `waveguide` | `ResonatorWaveguidePhyParams` |
| `[drives.*]`       | `driving`   | `DrivingPhyParams` |
| `[components.*]`   | `DuffingOscillator` | consumed as raw `physicsParams` (`omega`, `alpha`; used by `duffing_to_transmon`, `parametric_2Q1C`) |

NOTE: the `parametric_2Q1C` study reads `physicsParams.g_const` (dimensionless
prefactor of `g(t) = g_const*sqrt(omega_a*omega_b)`) on its `exchange_coupling`
interactions instead of `g`; it never constructs `ExchangeCouplingPhyParams`.

## Task TOML Layout (excerpt)

```toml
[metadata]
experiment_name = "propagator_spectrum"

[target]
qubit_name      = "qubit1"
resonator_name  = "res1"
coupling_name   = "q1_r1_coupling"
drive_name      = "res1_microwave"

# Hilbert-space truncations, keyed by component name.
[simParams.qubit1]
n_charge_cut = 30
n_energy_cut = 12

[floquet]
method          = "propagator"   # "propagator" | "Shirley"
n_steps         = 1000           # propagator only
reference       = "adiabatic"    # "adiabatic" | "bare"
charge_amp_step = 0.0628

# ... [pulse] (optional), [time], [sweep], etc. See
# studies/mist/task_config_example/paper_q1_v2_example.toml
```

`[simParams.<component_name>]` blocks are overlaid onto the matching device
component when the task is loaded, so the consumer sees a single combined
NamedTuple per component.

## Usage Pattern

```julia
# Repo root is the `SCQ` package; load everything with a single `using SCQ`.
import Pkg
ROOT = dirname(Base.current_project(@__DIR__))
Pkg.activate(ROOT)
using SCQ   # re-exports Transmon, Resonator, TransmonResonator, Driving, SimulationConfig, ...

cfg = load_mist_config(
    joinpath(ROOT, "devices_config", "paper_q1.toml"),
    joinpath(ROOT, "studies", "mist", "task_config_example", "paper_q1_v2_example.toml"),
)

t_params = TransmonPhyParams(;          cfg.qubit.physicsParams...)
t_sim    = TransmonSimParams(;          cfg.qubit.simParams...)      # from task file
res      = ResonatorPhyParams(;         cfg.resonator.physicsParams...)
coupling = TransmonResonatorPhyParams(; cfg.coupling.physicsParams...)
drive    = DrivingPhyParams(;           cfg.drive.physicsParams...)

cfg.floquet.method        # "propagator" | "Shirley"
cfg.floquet.charge_amp_step
cfg.pulse                 # NamedTuple or nothing (constant drive)
cfg.time                  # (stop_time, period_multiplier)
cfg.sweep.mode            # "grid" | "list"
cfg.sweep.grid            # NamedTuple or nothing
cfg.sweep.list            # Vector{NamedTuple} or nothing
```

For a single-component task (e.g. eigenstate), use
`load_eigenstate_config(device, task)` and access `cfg.component`. For
readout pulse shaping, use `load_readout_config(device, task)` and access
`cfg.pulse` / `cfg.readout`.

## Loaders Reference

| Function | Returns (top-level fields) |
|----------|---------------------------|
| `load_device_config(path)` | `components`, `interactions`, `drives` |
| `load_eigenstate_config(dev, task)` | `metadata`, `component` |
| `load_qq_coupling_config(dev, task)` | `metadata`, `qubit1`, `qubit2`, `coupling` |
| `load_coupled_dynamics_config(dev, task)` | `metadata`, `qubits`, `resonator`, `couplings`, `schedule`, `time`, `initial` |
| `load_mist_config(dev, task)` | `metadata`, `qubit`, `resonator`, `coupling`, `drive`, `waveguide`, `floquet`, `pulse`, `time`, `sweep` |
| `load_readout_config(dev, task)` | `metadata`, `resonator`, `drive`, `waveguide`, `pulse`, `readout` |

All loaders return `NamedTuple`s. Optional sections are `nothing` when absent.

## Units

- Frequencies / energies in TOML: **GHz**. There is **no automatic ×2π
  conversion** at load time — values are returned as written and any factor
  of 2π is applied (or not) by the consuming code, per its convention.
- Times: **ns**.
- Dimensionless quantities (`ng`, `photon_max`, etc.) are stored as-is.

Convention: $E = \hbar\omega$ with $\hbar = 1$, so frequency and energy are
interchangeable.

## Creating a New Device Config

1. Copy `paper_q1.toml`.
2. Edit `[components.*]`, `[interactions.*]`, `[drives.*]` for your chip.
3. Do **not** put `simParams` in the device file — those go in the task file
   under `[simParams.<component_name>]`.
4. Pair with a task TOML and load via `load_mist_config(...)` (or one of the
   other task loaders).
