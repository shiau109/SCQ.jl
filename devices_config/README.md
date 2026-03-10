# Simulation Configuration System

This directory contains TOML configuration files for transmon simulations. The config system makes it easy to switch between different parameter sets and ensures reproducible results.

## Available Configurations

- `APS.toml` - APS transmon parameters (Ec=0.202, Ej=6.721)
- `APS_TLS.toml` - APS parameters truncated to 2 levels (TLS)
- `google.toml` - Google-style transmon (Ec=0.195, Ej=23.55, stronger coupling)
- `MITI.toml` - MITI parameters (Ec=0.22, Ej=24.2)
- `single_transmon.toml` - Minimal single-transmon config

## Usage

```julia
# 1. Include only the physics modules you need + SimulationConfig
include("module/Transmon.jl")
include("module/SimulationConfig.jl")
using .Transmon, .SimulationConfig

# 2. Load config (returns a NamedTuple — no physics module dependencies)
cfg = load_config("config/single_transmon.toml")

# 3. View parameters
print_config(cfg)

# 4. Access values directly from NamedTuple
cfg.transmon.Ec          # angular frequency (already ×2π)
cfg.transmon_sim.n_charge_cut

# 5. Convert to typed physics structs via splatting
params = TransmonPhyParams(; cfg.transmon...)
sim    = TransmonSimParams(; cfg.transmon_sim...)
```

### Full simulation example (MIST)

```julia
# Include all needed physics modules
include("module/Transmon.jl")
include("module/Resonator.jl")
include("module/simulations/QR_coupling/Semiclassical.jl")
include("module/Floquet.jl")
include("module/SimulationConfig.jl")
using .Transmon, .Resonator, .MISTSemiclassical, .Floquet, .SimulationConfig

cfg = load_config("config/APS.toml")
print_config(cfg)

# Splat NamedTuples into typed structs
t_params = TransmonPhyParams(; cfg.transmon...)
t_sim    = TransmonSimParams(; cfg.transmon_sim...)
res      = ResonatorPhyParams(; cfg.resonator...)
drv      = DrivingPhyParams(; cfg.drive...)
```

## TOML Section → Config Fields

| TOML Section     | `cfg` field      | NamedTuple keys                     | Target Struct (in physics module)  |
|:-----------------|:-----------------|:------------------------------------|:-----------------------------------|
| `[transmon]`     | `cfg.transmon`     | Ec, Ej, ng                        | `TransmonPhyParams`                |
| `[transmon_sim]` | `cfg.transmon_sim` | n_charge_cut, n_energy_cut        | `TransmonSimParams`                |
| `[resonator]`    | `cfg.resonator`    | omega_r, kappa_c                  | `ResonatorPhyParams`               |
| `[drive]`        | `cfg.drive`        | omega_d, amplitude                | `DrivingPhyParams`                 |
| `[mist]`         | `cfg.mist`         | g, photon_max                     | `MISTSemiclassicalPhyParams`       |
| `[floquet]`      | `cfg.floquet`      | M_floquet, coeff_step             | `FloquetSimParams` / custom        |
| `[time]`         | `cfg.time`         | stop_time, period_multiplier      | — (config-only)                    |

Sections absent from the TOML file are `nothing`.

## Units

- All frequencies/energies in TOML are in **GHz**
- `load_config()` automatically multiplies by **2π** → angular frequency (rad·GHz ≡ rad/ns)
- Times are in **ns** (unchanged on load)
- Dimensionless quantities (`ng`, `photon_max`) are stored as-is

## Creating New Configurations

1. Copy an existing `.toml` file
2. Modify the parameters as needed
3. Save with a descriptive name
4. Load via `cfg = load_config("path/to/new_config.toml")`