module SimulationConfig

using TOML

export load_device_config, load_eigenstate_config, load_mist_config, load_readout_config
export load_qr_coupling_config
export print_device_config, list_configs

# ═══════════════════════════════════════════════════════════════════════
# Internal helpers
# ═══════════════════════════════════════════════════════════════════════

"""
    _dict_to_namedtuple(d::Dict) → NamedTuple

Convert a flat Dict{String,Any} to a NamedTuple. Non-recursive.
"""
function _dict_to_namedtuple(d::Dict)
    ks = Tuple(Symbol.(keys(d)))
    vs = Tuple(values(d))
    return NamedTuple{ks}(vs)
end

"""
    _parse_entry(entry::Dict) → NamedTuple

Parse a single component / interaction / drive entry from device TOML.
Returns a NamedTuple with `type`, `physicsParams`, `simParams`, and any
target fields (`target`, `target_1`, `target_2`).
"""
function _parse_entry(entry::Dict)
    result = Dict{Symbol, Any}()
    result[:type] = get(entry, "type", "unknown")

    # Target references (interactions/drives)
    for key in ("target", "target_1", "target_2")
        if haskey(entry, key)
            result[Symbol(key)] = entry[key]
        end
    end

    # physicsParams / simParams sub-tables
    result[:physicsParams] = if haskey(entry, "physicsParams")
        _dict_to_namedtuple(entry["physicsParams"])
    else
        nothing
    end

    result[:simParams] = if haskey(entry, "simParams")
        _dict_to_namedtuple(entry["simParams"])
    else
        nothing
    end

    return NamedTuple{Tuple(keys(result))}(Tuple(values(result)))
end

"""
    _parse_section(d::Dict, section::String) → NamedTuple | nothing

Parse a top-level device section (`components`, `interactions`, `drives`).
Each sub-key becomes a named field containing a parsed entry.
"""
function _parse_section(d::Dict, section::String)
    if !haskey(d, section)
        return nothing
    end
    sec = d[section]
    entries = Dict{Symbol, Any}()
    for (name, entry) in sec
        entries[Symbol(name)] = _parse_entry(entry)
    end
    ks = Tuple(keys(entries))
    vs = Tuple(values(entries))
    return NamedTuple{ks}(vs)
end

"""
    _attach_sim_params(component, task::Dict, comp_name::String) → NamedTuple

Overlay numerical-truncation parameters from the task TOML onto a device
component. Task TOMLs may declare `[simParams.<component_name>]` blocks; if
present, that block replaces the component's `simParams` field. Otherwise
the component is returned unchanged (preserving any device-side `simParams`
for backward compatibility).
"""
function _attach_sim_params(component, task::Dict, comp_name::String)
    haskey(task, "simParams") || return component
    block = task["simParams"]
    haskey(block, comp_name) || return component
    sp = _dict_to_namedtuple(block[comp_name])
    return merge(component, (; simParams = sp))
end

"""
    _find_by_target(section, target_name::String; target_field=:target) → (name, entry)

Search a parsed section for the first entry whose `target_field` matches `target_name`.
Returns `(entry_name::Symbol, entry::NamedTuple)`.
"""
function _find_by_target(section, target_name::String; target_field::Symbol=:target)
    for name in keys(section)
        entry = section[name]
        if hasproperty(entry, target_field) && getproperty(entry, target_field) == target_name
            return (name, entry)
        end
    end
    return nothing
end

"""
    _find_waveguide(interactions, resonator_name) -> entry | nothing

Auto-detect the resonator <-> environment (waveguide) interaction in the
device's `interactions` section. Matches any single-`target` interaction
whose `target` equals `resonator_name`. Returns `nothing` if absent.
"""
function _find_waveguide(interactions, resonator_name::String)
    interactions === nothing && return nothing
    hit = _find_by_target(interactions, resonator_name; target_field=:target)
    hit === nothing && return nothing
    return hit[2]
end

"""
    _find_interaction(section, name1::String, name2::String) → (name, entry)

Search interactions for one linking `name1` and `name2` (in either order).
"""
function _find_interaction(section, name1::String, name2::String)
    for name in keys(section)
        entry = section[name]
        t1 = hasproperty(entry, :target_1) ? entry.target_1 : nothing
        t2 = hasproperty(entry, :target_2) ? entry.target_2 : nothing
        if (t1 == name1 && t2 == name2) || (t1 == name2 && t2 == name1)
            return (name, entry)
        end
    end
    return nothing
end

# ═══════════════════════════════════════════════════════════════════════
# Device config loader
# ═══════════════════════════════════════════════════════════════════════

"""
    load_device_config(filepath::String) → NamedTuple

Load a device TOML file and return a NamedTuple with fields:
- `components`: named components, each with `type`, `physicsParams`, `simParams`
- `interactions`: named interactions, each with `type`, `target_1`, `target_2`, `physicsParams`
- `drives`: named drives, each with `type`, `target`, `physicsParams`

No unit conversion is performed — all values stay as written in the TOML (GHz, ns).

## Example
```julia
dev = load_device_config("devices_config/new_device.toml")
dev.components.qubit1.physicsParams.Ec  # 0.195 (GHz)
dev.interactions.q1_r1_coupling.physicsParams.g  # 0.1 (GHz)
```
"""
function load_device_config(filepath::String)
    d = TOML.parsefile(filepath)
    components   = _parse_section(d, "components")
    interactions = _parse_section(d, "interactions")
    drives       = _parse_section(d, "drives")
    return (; components, interactions, drives)
end

# ═══════════════════════════════════════════════════════════════════════
# Task config loaders
# ═══════════════════════════════════════════════════════════════════════

"""
    load_eigenstate_config(device_path, task_path) → NamedTuple

Load an eigenstate task. Returns:
- `metadata`: experiment metadata
- `component`: the targeted component (type, physicsParams, simParams)

## Task TOML format
```toml
[metadata]
experiment_name = "simple_sim"

[target]
active_component = "qubit1"
```

## Example
```julia
cfg = load_eigenstate_config("devices_config/new_device.toml", "single_transmon/task_config/eigenstate.toml")
t_params = TransmonPhyParams(; cfg.component.physicsParams...)
t_sim    = TransmonSimParams(; cfg.component.simParams...)
```
"""
function load_eigenstate_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    target_sec = task["target"]
    comp_name = target_sec["active_component"]
    component = dev.components[Symbol(comp_name)]
    component = _attach_sim_params(component, task, comp_name)

    return (; metadata, component)
end

"""
    load_mist_config(device_path, task_path) → NamedTuple

Unified loader for all MIST tasks (Floquet spectrum, time-dependent, sweep).
Returns a consistent shape with `nothing` for absent optional sections:
- `metadata`: experiment metadata
- `qubit`, `resonator`, `coupling`, `drive`: device components
- `mist`: (method, coeff_step, reference, Shirley, propagator)
- `time`: (stop_time, period_multiplier) or `nothing`
- `sweep`: (ng_length, A_length, photon_max) or `nothing`

## Task TOML format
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
"""
function load_mist_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    target_sec = task["target"]
    qname = target_sec["qubit_name"]
    rname = target_sec["resonator_name"]
    qubit     = _attach_sim_params(dev.components[Symbol(qname)], task, qname)
    resonator = _attach_sim_params(dev.components[Symbol(rname)], task, rname)
    coupling  = dev.interactions[Symbol(target_sec["coupling_name"])]
    drive     = dev.drives[Symbol(target_sec["drive_name"])]
    waveguide = _find_waveguide(dev.interactions, rname)

    # --- [MIST] section ---
    mist_sec = task["MIST"]
    mist_params = Dict{Symbol,Any}()
    # Collect shared (scalar) params — skip sub-tables
    for (k, v) in mist_sec
        v isa Dict || (mist_params[Symbol(k)] = v)
    end
    # Method-specific sub-tables
    mist_params[:Shirley] = haskey(mist_sec, "Shirley") ?
        _dict_to_namedtuple(mist_sec["Shirley"]) : nothing
    mist_params[:propagator] = haskey(mist_sec, "propagator") ?
        _dict_to_namedtuple(mist_sec["propagator"]) : nothing
    mist = NamedTuple{Tuple(keys(mist_params))}(Tuple(values(mist_params)))

    # --- Optional sections ---
    time_params = haskey(task, "time") ? _dict_to_namedtuple(task["time"]) : nothing
    sweep_params = haskey(task, "sweep") ? _dict_to_namedtuple(task["sweep"]) : nothing

    return (; metadata, qubit, resonator, coupling, drive, waveguide, mist, time=time_params, sweep=sweep_params)
end

"""
    load_qr_coupling_config(device_path, task_path) → NamedTuple

Load an undriven qubit-resonator coupling task. Returns:
- `metadata`: experiment metadata (or `nothing`)
- `qubit`:     transmon component (with simParams overlay)
- `resonator`: resonator component (with simParams overlay, e.g. `dim`)
- `coupling`:  transmon-resonator interaction

No drive, no waveguide — this is the static dispersive Hamiltonian

    H_tr = omega_r a^dag a + H_t - i g (n_t - n_g)(a - a^dag)

## Task TOML format
```toml
[metadata]
experiment_name = "qubit_resonator_coupling"

[target]
qubit_name     = "qubit1"
resonator_name = "res1"
coupling_name  = "q1_r1_coupling"

[simParams.qubit1]
n_charge_cut = 30
n_energy_cut = 12

[simParams.res1]
dim = 20
```

## Example
```julia
cfg = load_qr_coupling_config("devices_config/paper_q1.toml",
                              "single_transmon/task_config/qubit_resonator_coupling.toml")
t_params = TransmonPhyParams(; cfg.qubit.physicsParams...)
t_sim    = TransmonSimParams(; cfg.qubit.simParams...)
res      = ResonatorPhyParams(; cfg.resonator.physicsParams...)
n_res    = cfg.resonator.simParams.dim
coupling = TransmonResonatorPhyParams(; cfg.coupling.physicsParams...)
```
"""
function load_qr_coupling_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    target_sec = task["target"]
    qname = target_sec["qubit_name"]
    rname = target_sec["resonator_name"]
    qubit     = _attach_sim_params(dev.components[Symbol(qname)], task, qname)
    resonator = _attach_sim_params(dev.components[Symbol(rname)], task, rname)
    coupling  = dev.interactions[Symbol(target_sec["coupling_name"])]

    return (; metadata, qubit, resonator, coupling)
end

"""
    load_readout_config(device_path, task_path) → NamedTuple

Load a readout pulse-shaping task. Returns:
- `metadata`: experiment metadata (or `nothing`)
- `resonator`: target resonator component
- `drive`: target readout drive
- `pulse`: flat NamedTuple suitable for splatting into `PulseShapeParams`
  (pulse_shape, phase_correction, time, ti, Du, first_step_Du, third_step_Du,
  samples_per_ns), or `nothing` if `[readout]` is absent in the task TOML.
- `readout`: NamedTuple with any remaining readout-physics params (may be
  empty), or `nothing` if `[readout]` is absent.

The `[readout]` section is optional so that this loader can be called
alongside `load_mist_config` on plain MIST task files: when missing, both
`pulse` and `readout` are `nothing`, signalling that callers should fall
back to a constant (unshaped) drive.

## Task TOML format
```toml
[metadata]
experiment_name = "readout_pulse_shaping"

[target]
resonator_name = "res1"
drive_name     = "res1_microwave"

[readout]
pulse_shape      = "ThreeStep"
phase_correction = false

    [readout.timing]
    time           = 6000
    ti             = 0
    Du             = 4000
    first_step_Du  = 800
    third_step_Du  = 800
    samples_per_ns = 10
```
"""
function load_readout_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    target_sec = task["target"]
    rname = target_sec["resonator_name"]
    resonator = _attach_sim_params(dev.components[Symbol(rname)], task, rname)
    drive     = dev.drives[Symbol(target_sec["drive_name"])]
    waveguide = _find_waveguide(dev.interactions, rname)

    # --- [readout] section is optional; if absent, return nothing for both
    # `pulse` and `readout` so callers can branch on plain (constant) drive.
    if !haskey(task, "readout")
        return (; metadata, resonator, drive, waveguide, pulse = nothing, readout = nothing)
    end

    # --- [readout] section: split into pulse-shape kwargs vs readout physics ---
    readout_sec = task["readout"]
    timing      = get(readout_sec, "timing", Dict{String,Any}())

    pulse_keys = ("pulse_shape", "phase_correction")
    pulse_dict = Dict{Symbol,Any}()
    for k in pulse_keys
        if haskey(readout_sec, k)
            pulse_dict[Symbol(k)] = readout_sec[k]
        end
    end
    for (k, v) in timing
        pulse_dict[Symbol(k)] = v
    end
    pulse = NamedTuple{Tuple(keys(pulse_dict))}(Tuple(values(pulse_dict)))

    # Remaining readout-physics scalars (everything else under [readout] except `timing`
    # and the pulse-shape kwargs already consumed above).
    readout_dict = Dict{Symbol,Any}()
    for (k, v) in readout_sec
        k == "timing" && continue
        k in pulse_keys && continue
        readout_dict[Symbol(k)] = v
    end
    readout = NamedTuple{Tuple(keys(readout_dict))}(Tuple(values(readout_dict)))

    return (; metadata, resonator, drive, waveguide, pulse, readout)
end

# ═══════════════════════════════════════════════════════════════════════
# Utilities
# ═══════════════════════════════════════════════════════════════════════

"""
    list_configs(dir = "devices_config") → Vector{String}

List all `.toml` files in a directory.
"""
function list_configs(config_dir::String = "devices_config")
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
    print_device_config(cfg)

Pretty-print a device configuration loaded by `load_device_config`.
"""
function print_device_config(cfg)
    println("══════════════════ Device Config ══════════════════")

    if cfg.components !== nothing
        println("── Components ──")
        for name in keys(cfg.components)
            comp = cfg.components[name]
            println("  [$name]  type = $(comp.type)")
            if comp.physicsParams !== nothing
                for k in keys(comp.physicsParams)
                    println("    $k = $(comp.physicsParams[k])")
                end
            end
            if comp.simParams !== nothing
                for k in keys(comp.simParams)
                    println("    $k = $(comp.simParams[k])")
                end
            end
        end
    end

    if cfg.interactions !== nothing
        println("── Interactions ──")
        for name in keys(cfg.interactions)
            inter = cfg.interactions[name]
            targets = String[]
            hasproperty(inter, :target_1) && push!(targets, inter.target_1)
            hasproperty(inter, :target_2) && push!(targets, inter.target_2)
            println("  [$name]  type = $(inter.type)  targets = $(join(targets, " ↔ "))")
            if inter.physicsParams !== nothing
                for k in keys(inter.physicsParams)
                    println("    $k = $(inter.physicsParams[k])")
                end
            end
        end
    end

    if cfg.drives !== nothing
        println("── Drives ──")
        for name in keys(cfg.drives)
            drv = cfg.drives[name]
            tgt = hasproperty(drv, :target) ? drv.target : "?"
            println("  [$name]  type = $(drv.type)  target = $tgt")
            if drv.physicsParams !== nothing
                for k in keys(drv.physicsParams)
                    println("    $k = $(drv.physicsParams[k])")
                end
            end
        end
    end

    println("═══════════════════════════════════════════════════")
end

end # module SimulationConfig
