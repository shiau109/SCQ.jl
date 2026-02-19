# Simulation Configuration System

This directory contains TOML configuration files for transmon simulations. The config system makes it easy to switch between different parameter sets and ensures reproducible results.

## Available Configurations

- `transmon_default.toml` - Default parameters matching the original hardcoded values
- `transmon_high_freq.toml` - High-frequency drive scenario with stronger coupling  
- `transmon_minimal.toml` - Minimal parameters for quick testing and development

## Usage

To use a different configuration in your simulation:

1. **List available configs:**
   ```julia
   SimulationConfig.list_configs("../config")
   ```

2. **Load a specific config:**
   ```julia
   # Change this line in the notebook
   config_file = "../config/transmon_high_freq.toml"  # or any other config
   params = SimulationConfig.load_config(config_file)
   ```

3. **View loaded parameters:**
   ```julia
   SimulationConfig.print_config(params)
   ```

## Creating New Configurations

To create a new parameter set:

1. Copy an existing `.toml` file
2. Modify the parameters as needed
3. Save with a descriptive name (e.g., `transmon_my_experiment.toml`)
4. Load it by changing the `config_file` variable in the notebook

## Parameter Sections

- **[physical_params]** - Physical properties of the transmon device
- **[simulation_params]** - Numerical simulation settings
- **[time_params]** - Time evolution parameters  
- **[sweep_params]** - Parameter sweep settings
- **[output_params]** - Plotting and output configuration

## Units

- All frequencies are stored in GHz in the TOML files
- The config loader automatically converts to angular frequencies (rad/s) for calculations
- Time is in inverse GHz units
- Dimensionless parameters (ng, ratios) are stored as-is

## Benefits

- **Easy parameter switching** - Just change one line to use different settings
- **Reproducible results** - Config file documents exact parameters used
- **Parameter sweeps** - Create multiple configs for systematic studies  
- **Version control** - Track parameter changes separately from code
- **Documentation** - Comments in TOML files explain parameter meanings