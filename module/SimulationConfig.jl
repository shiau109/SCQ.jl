
using TOML

using Transmon           # Bring in the structs

"""
    PhysicalParameters

Structure containing physical parameters of the transmon system.
All frequency parameters are converted to radians (multiplied by 2π).
"""
struct PhysicalParameters
    Ec::Float64           # Charging energy (rad/s)
    Ej::Float64           # Josephson energy (rad/s)
    ng::Float64           # Gate charge
    g::Float64            # Qubit-resonator coupling (rad/s)
    omega_d::Float64      # Drive frequency (rad/s)
    omega_r::Float64      # Resonator frequency (rad/s)
    kappa::Float64        # Resonator decay rate (rad/s)
end

"""
    SimulationParameters

Structure containing numerical simulation parameters.
"""
struct SimulationParameters
    n_charge_cut::Int                    # Charge basis cutoff
    n_energy_cut::Union{Int, Nothing}    # Energy basis cutoff
    photon_max::Int                      # Maximum photon number
end

"""
    FloquetParameters

Structure containing Floquet method parameters.
"""
struct FloquetParameters
    M_floquet::Int        # Number of Floquet harmonics

    coeff_step::Float64   # Coefficient step size (GHz)
end

"""
    TimeParameters

Structure containing time evolution parameters.
"""
struct TimeParameters
    stop_time::Float64        # Simulation stop time
    period_multiplier::Float64 # Time steps per period multiplier
end

"""
    Configuration

Main configuration structure containing all parameter groups.
"""
struct Configuration
    physical::PhysicalParameters
    simulation::SimulationParameters
    floquet::FloquetParameters
    time::TimeParameters
end

"""
    load_config(config_file::String)

Load simulation parameters from a TOML configuration file.
Automatically converts frequency parameters from GHz to angular frequency (rad/s).

# Arguments
- `config_file`: Path to the TOML configuration file

# Returns
- `Configuration`: Struct containing all parameter groups
"""
function load_config(config_file::String)
    config = TOML.parsefile(config_file)
    
    # Extract sections
    phys = config["physical_params"]
    sim = config["simulation_params"] 
    floquet = config["Floquet_param"]
    time = config["time_params"]
    
    # Create PhysicalParameters (convert frequencies from GHz to angular frequency)
    physical_params = PhysicalParameters(
        phys["Ec"] * 2π,         # Charging energy
        phys["Ej"] * 2π,         # Josephson energy
        phys["ng"],              # Gate charge
        phys["g"] * 2π,          # Coupling strength
        phys["omega_d"] * 2π,    # Drive frequency
        phys["omega_r"] * 2π,    # Resonator frequency
        phys["kappa"] * 2π       # Decay rate
    )
    
    # Handle n_energy_cut (can be nothing)
    n_energy_cut = sim["n_energy_cut"]
    if n_energy_cut == "nothing" || n_energy_cut == nothing
        n_energy_cut = nothing
    else
        n_energy_cut = Int(n_energy_cut)
    end
    
    # Create SimulationParameters
    simulation_params = SimulationParameters(
        sim["n_charge_cut"],     # Charge basis cutoff
        n_energy_cut,            # Energy basis cutoff
        sim["photon_max"]    # Maximum photon number
    )
    
    # Create FloquetParameters
    floquet_params = FloquetParameters(
        floquet["M_floquet"],    # Number of Floquet harmonics
        floquet["coeff_step"]* 2π     # Coefficient step size
    )
    
    # Create TimeParameters
    time_params = TimeParameters(
        time["stop_time"],           # Simulation stop time
        time["period_multiplier"]    # Period multiplier
    )
    
    return Configuration(physical_params, simulation_params, floquet_params, time_params)
end

"""
    list_configs(config_dir::String = "config")

List all available TOML configuration files in the config directory.
"""
function list_configs(config_dir::String = "config")
    if !isdir(config_dir)
        println("Config directory '$config_dir' does not exist")
        return String[]
    end
    
    toml_files = filter(f -> endswith(f, ".toml"), readdir(config_dir))
    if isempty(toml_files)
        println("No TOML config files found in '$config_dir'")
        return String[]
    end
    
    println("Available configuration files:")
    for (i, file) in enumerate(toml_files)
        println("  $i. $file")
    end
    
    return toml_files
end

"""
    print_config(config::Configuration)

Print a summary of the configuration parameters in a readable format.
"""
function print_config(config::Configuration)
    println("=== Simulation Configuration ===")
    
    println("Physical Parameters:")
    println("  Ec = $(config.physical.Ec/(2π)) GHz")
    println("  Ej = $(config.physical.Ej/(2π)) GHz")
    println("  ng = $(config.physical.ng)")
    println("  g = $(config.physical.g/(2π)) GHz") 
    println("  ω_d = $(config.physical.omega_d/(2π)) GHz")
    println("  ω_r = $(config.physical.omega_r/(2π)) GHz")
    println("  κ = $(config.physical.kappa/(2π)) GHz")
    
    println("\nSimulation Parameters:")
    println("  n_charge_cut = $(config.simulation.n_charge_cut)")
    println("  n_energy_cut = $(config.simulation.n_energy_cut)")
    println("  photon_max = $(config.simulation.photon_max)")
    
    println("\nFloquet Parameters:")
    println("  M_floquet = $(config.floquet.M_floquet)")
    println("  coeff_step = $(config.floquet.coeff_step/(2π)) GHz")
    
    println("\nTime Parameters:")
    println("  stop_time = $(config.time.stop_time)")
    println("  T_period multiplier = $(config.time.period_multiplier)")
    
    println("=== End Configuration ===")
end


"""
    amp_func(config::Configuration, a_max::Float64, t::Float64)

Amplitude function with exponential ramp-up.

# Arguments
- `config`: Configuration struct containing physical parameters
- `a_max`: Maximum amplitude
- `t`: Time
"""
function amp_func(config::Configuration, a_max::Float64, t::Float64)     
    return a_max * (1 - exp(-config.physical.kappa * t / 2)) 
end

"""
    coherent_resonator_field(p, t::Float64)

Calculate coherent resonator field evolution.

# Arguments
- `p`: Parameter object containing physical parameters
- `t`: Time
"""
function coherent_resonator_field(p, t::Float64)
    Delta = p.omega_r - p.omega_d
    Gamma = (p.kappa / 2.0) + (im * Delta)
    alpha_ss = (-im * p.a_max) / Gamma
    return alpha_ss + (p.a_0 - alpha_ss) * exp(-Gamma * t)
end

function load_transmon_params(filepath::String)
    dict = TOML.parsefile(filepath)
    
    # If the block is missing entirely, return defaults
    if !haskey(dict, "physical_params")
        return TransmonParams()
    end
    
    p = dict["physical_params"]
    kwargs = Dict{Symbol, Any}()
    haskey(p, "Ec") && (kwargs[:Ec] = p["Ec"])
    haskey(p, "Ej") && (kwargs[:Ej] = p["Ej"])
    haskey(p, "ng") && (kwargs[:ng] = p["ng"])
    
    return TransmonParams(; kwargs...)
end

# Convenience accessor functions for easier parameter access
"""
    get_coupling(config::Configuration)

Get the coupling strength from configuration.
"""
get_coupling(config::Configuration) = config.physical.g

"""
    get_drive_frequency(config::Configuration)

Get the drive frequency from configuration.
"""
get_drive_frequency(config::Configuration) = config.physical.omega_d

"""
    get_resonator_frequency(config::Configuration)

Get the resonator frequency from configuration.
"""
get_resonator_frequency(config::Configuration) = config.physical.omega_r

"""
    get_decay_rate(config::Configuration)

Get the decay rate from configuration.
"""
get_decay_rate(config::Configuration) = config.physical.kappa

"""
    get_charge_cutoff(config::Configuration)

Get the charge basis cutoff from configuration.
"""
get_charge_cutoff(config::Configuration) = config.simulation.n_charge_cut

"""
    get_energy_cutoff(config::Configuration)

Get the energy basis cutoff from configuration.
"""
get_energy_cutoff(config::Configuration) = config.simulation.n_energy_cut

"""
    get_floquet_harmonics(config::Configuration)

Get the number of Floquet harmonics from configuration.
"""
get_floquet_harmonics(config::Configuration) = config.floquet.M_floquet
