module SimulationConfig

using TOML

export load_config, print_config, list_configs

# ═══════════════════════════════════════════════════════════════════════
# TOML → NamedTuple config
# ═══════════════════════════════════════════════════════════════════════

"""
    load_config(filepath::String) → NamedTuple

Load a TOML configuration file and return a NamedTuple whose fields mirror
the TOML `[sections]`.  This module has **zero** dependencies on physics
modules — it only parses TOML and converts units.

**Unit convention**
- TOML values: frequencies / energies in **GHz**, times in **ns**.
- All frequency / energy fields are multiplied by **2π** to give angular
  frequency (rad · GHz ≡ rad / ns).
- Dimensionless quantities (`ng`, `photon_max`) and integers are unchanged.
- Sections **absent** from the TOML file are stored as `nothing`.

**Converting to physics structs (in notebook code):**
```julia
cfg = load_config("config/APS.toml")
params = TransmonPhyParams(; cfg.transmon...)
sim    = TransmonSimParams(; cfg.transmon_sim...)
res    = ResonatorPhyParams(; cfg.resonator...)
```
"""
function load_config(filepath::String)
    d = TOML.parsefile(filepath)

    # ── [transmon] (always present — uses defaults if missing) ─────
    sec = get(d, "transmon", Dict())
    transmon = (
        Ec = get(sec, "Ec", 0.202) * 2π,
        Ej = get(sec, "Ej", 6.721) * 2π,
        ng = get(sec, "ng", 0.0),
    )

    # ── [transmon_sim] (always present — uses defaults if missing) ─
    sec = get(d, "transmon_sim", Dict())
    ne  = get(sec, "n_energy_cut", 10)
    ne  = (ne === nothing || ne == "nothing") ? nothing : Int(ne)
    transmon_sim = (
        n_charge_cut = get(sec, "n_charge_cut", 20),
        n_energy_cut = ne,
    )

    # ── [resonator] (optional) ─────────────────────────────────────
    resonator = if haskey(d, "resonator")
        sec = d["resonator"]
        (
            omega_r = get(sec, "omega_r", 6.0) * 2π,
            kappa_c = get(sec, "kappa_c", 0.0) * 2π,
        )
    else
        nothing
    end

    # ── [drive] (optional) ─────────────────────────────────────────
    drive = if haskey(d, "drive")
        sec = d["drive"]
        (
            omega_d   = get(sec, "omega_d", 6.0) * 2π,
            amplitude = get(sec, "amplitude", 0.0) * 2π,
        )
    else
        nothing
    end

    # ── [mist] (optional) ──────────────────────────────────────────
    mist = if haskey(d, "mist")
        sec = d["mist"]
        (
            g          = get(sec, "g", 0.0) * 2π,
            photon_max = Float64(get(sec, "photon_max", 1000)),
        )
    else
        nothing
    end

    # ── [floquet] (optional) ───────────────────────────────────────
    floquet = if haskey(d, "floquet")
        sec = d["floquet"]
        (
            M_floquet  = get(sec, "M_floquet", 5),
            coeff_step = get(sec, "coeff_step", 0.0) * 2π,
        )
    else
        nothing
    end

    # ── [time] (optional) ──────────────────────────────────────────
    time = if haskey(d, "time")
        sec = d["time"]
        (
            stop_time         = Float64(get(sec, "stop_time", 1000)),
            period_multiplier = Float64(get(sec, "period_multiplier", 50)),
        )
    else
        nothing
    end

    return (;
        transmon, transmon_sim, resonator, drive,
        mist, floquet, time,
    )
end

# ═══════════════════════════════════════════════════════════════════════
# Utilities
# ═══════════════════════════════════════════════════════════════════════

"""
    list_configs(dir = "config") → Vector{String}

List all `.toml` files in a directory.
"""
function list_configs(config_dir::String = "config")
    if !isdir(config_dir)
        println("Directory '$config_dir' not found.")
        return String[]
    end
    files = filter(f -> endswith(f, ".toml"), readdir(config_dir))
    if isempty(files)
        println("No .toml files in '$config_dir'.")
    else
        println("Available configs:")
        for (i, f) in enumerate(files)
            println("  $i. $f")
        end
    end
    return files
end

"""
    print_config(cfg)

Pretty-print configuration NamedTuple, converting angular frequencies back to GHz.
"""
function print_config(cfg)
    println("══════════════════ SimConfig ══════════════════")

    println("[transmon]")
    println("  Ec       = $(cfg.transmon.Ec / 2π) GHz")
    println("  Ej       = $(cfg.transmon.Ej / 2π) GHz")
    println("  Ej/Ec    = $(round(cfg.transmon.Ej / cfg.transmon.Ec, digits=2))")
    println("  ng       = $(cfg.transmon.ng)")

    println("[transmon_sim]")
    println("  n_charge_cut = $(cfg.transmon_sim.n_charge_cut)")
    println("  n_energy_cut = $(cfg.transmon_sim.n_energy_cut)")

    if cfg.resonator !== nothing
        println("[resonator]")
        println("  ω_r      = $(cfg.resonator.omega_r / 2π) GHz")
        println("  κ_c      = $(cfg.resonator.kappa_c / 2π) GHz")
    end

    if cfg.drive !== nothing
        println("[drive]")
        println("  ω_d      = $(cfg.drive.omega_d / 2π) GHz")
        println("  amplitude = $(cfg.drive.amplitude / 2π) GHz")
    end

    if cfg.mist !== nothing
        println("[mist]")
        println("  g          = $(cfg.mist.g / 2π) GHz")
        println("  photon_max = $(cfg.mist.photon_max)")
    end

    if cfg.floquet !== nothing
        println("[floquet]")
        println("  M_floquet  = $(cfg.floquet.M_floquet)")
        println("  coeff_step = $(cfg.floquet.coeff_step / 2π) GHz")
    end

    if cfg.time !== nothing
        println("[time]")
        println("  stop_time        = $(cfg.time.stop_time) ns")
        println("  period_multiplier = $(cfg.time.period_multiplier)")
    end

    println("═══════════════════════════════════════════════")
end

end # module SimulationConfig
