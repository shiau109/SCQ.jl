
using TOML

"""
    SimulationParameters

Structure containing all simulation parameters with proper units.
All frequency parameters are converted to radians (multiplied by 2π).
"""
struct SimulationParameters
    # Physical parameters (converted to radians)
    Ec::Float64           # Charging energy  
    Ej::Float64           # Josephson energy
    ng::Float64           # Gate charge
    g::Float64            # Coupling strength
    omega_d::Float64      # Drive frequency
    kappa::Float64        # Decay rate
    
    # Simulation parameters
    n_charge_cut::Int
    n_energy_cut::Union{Int, Nothing}
    M_floquet::Int


    # Time parameters
    stop_time::Float64
    period_multiplier::Int
    
    # Sweep parameters
    init_state::Int
    amp_max::Float64
    d_amp::Float64
    

end

"""
    load_config(config_file::String)

Load simulation parameters from a TOML configuration file.
Automatically converts frequency parameters from GHz to angular frequency (rad/s).

# Arguments
- `config_file`: Path to the TOML configuration file

# Returns
- `SimulationParameters`: Struct containing all simulation parameters
"""
function load_config(config_file::String)
    config = TOML.parsefile(config_file)
    
    # Extract sections
    phys = config["physical_params"]
    sim = config["simulation_params"] 
    time = config["time_params"]
    sweep = config["sweep_params"]
    
    # Convert frequencies from GHz to angular frequency (multiply by 2π)
    Ec = phys["Ec"] * 2π
    Ej = phys["Ej"] * 2π
    g = phys["g"] * 2π
    omega_d = phys["omega_d"] * 2π
    kappa = phys["kappa"] * 2π 
    
    # Handle n_energy_cut (can be nothing)
    n_energy_cut = sim["n_energy_cut"]
    if n_energy_cut == "nothing" || n_energy_cut == nothing
        n_energy_cut = nothing
    else
        n_energy_cut = Int(n_energy_cut)
    end
    
    return SimulationParameters(
        Ec, Ej, phys["ng"], g, omega_d, kappa,
        sim["n_charge_cut"], n_energy_cut, sim["M_floquet"],
        time["stop_time"], time["period_multiplier"],
        sweep["init_state"], sweep["amp_max"]*2π, sweep["d_amp"]*2π
    )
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
    print_config(params::SimulationParameters)

Print a summary of the simulation parameters in a readable format.
"""
function print_config(params::SimulationParameters)
    println("=== Simulation Configuration ===")
    println("Physical Parameters:")
    println("  Ec = $(params.Ec/(2π)) GHz")
    println("  Ej = $(params.Ej/(2π)) GHz")
    println("  ng = $(params.ng)")
    println("  g = $(params.g/(2π)) GHz") 
    println("  ω_d = $(params.omega_d/(2π)) GHz")
    println("  κ = $(params.kappa/(2π)) GHz")
    
    println("\nSimulation Parameters:")
    println("  n_charge_cut = $(params.n_charge_cut)")
    println("  n_energy_cut = $(params.n_energy_cut)")
    println("  M_floquet = $(params.M_floquet)")
    
    println("\nTime Parameters:")
    println("  stop_time = $(params.stop_time)")
    println("  T_period multiplier = $(params.period_multiplier)")
    
    println("\nSweep Parameters:")
    println("  amp_max = $(params.amp_max)")
    println("  d_amp = $(params.d_amp)")
    
    println("=== End Configuration ===")
end


function amp_func(p, t)     
    return p.A * (1 - exp(-p.kappa * t / 2)) 
end 

function amp_to_photon(A, g)
    return (A/(2*g))^2
end