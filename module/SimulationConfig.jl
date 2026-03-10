module SimulationConfig

using TOML

export load_device_config, load_eigenstate_config, load_floquet_config, load_propagator_config, load_mist_semiclassical_config, load_mist_sweep_config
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
    comp_name = Symbol(target_sec["active_component"])
    component = dev.components[comp_name]

    return (; metadata, component)
end

"""
    load_floquet_config(device_path, task_path) → NamedTuple

Load a Floquet spectrum task. Returns:
- `metadata`, `qubit`, `resonator`, `coupling`, `drive`
- `floquet`: (M_floquet, coeff_step, ...)

## Task TOML format
```toml
[metadata]
experiment_name = "simple_sim"

[target]
qubit_name = "qubit1"
resonator_name = "res1"
coupling_name = "q1_r1_coupling"
drive_name = "res1_microwave"

[size]
M_floquet = 3

[sweep]
coeff_step = 0.020
```
"""
function load_floquet_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    target_sec = task["target"]
    qubit     = dev.components[Symbol(target_sec["qubit_name"])]
    resonator = dev.components[Symbol(target_sec["resonator_name"])]
    coupling  = dev.interactions[Symbol(target_sec["coupling_name"])]
    drive     = dev.drives[Symbol(target_sec["drive_name"])]

    floquet_params = Dict{Symbol,Any}()
    for section_name in ("size", "sweep", "state_mapping")
        if haskey(task, section_name)
            for (k, v) in task[section_name]
                floquet_params[Symbol(k)] = v
            end
        end
    end
    floquet = NamedTuple{Tuple(keys(floquet_params))}(Tuple(values(floquet_params)))

    return (; metadata, qubit, resonator, coupling, drive, floquet)
end

"""
    load_mist_semiclassical_config(device_path, task_path) → NamedTuple

Load a MIST semiclassical time-dependent task. Returns:
- `metadata`, `qubit`, `resonator`, `coupling`, `drive`
- `time`: (stop_time, period_multiplier, ...)

## Task TOML format
```toml
[metadata]
experiment_name = "simple_sim"

[target]
qubit_name = "qubit1"
resonator_name = "res1"
coupling_name = "q1_r1_coupling"
drive_name = "res1_microwave"

[time]
stop_time = 4000
period_multiplier = 50
```
"""
function load_mist_semiclassical_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    target_sec = task["target"]
    qubit     = dev.components[Symbol(target_sec["qubit_name"])]
    resonator = dev.components[Symbol(target_sec["resonator_name"])]
    coupling  = dev.interactions[Symbol(target_sec["coupling_name"])]
    drive     = dev.drives[Symbol(target_sec["drive_name"])]

    time_params = if haskey(task, "time")
        _dict_to_namedtuple(task["time"])
    else
        nothing
    end

    return (; metadata, qubit, resonator, coupling, drive, time=time_params)
end

"""
    load_mist_sweep_config(device_path, task_path) → NamedTuple

Load a MIST semiclassical 2D sweep task. Returns:
- `metadata`, `qubit`, `resonator`, `coupling`, `drive`
- `time`: (stop_time, period_multiplier, ...)
- `sweep`: (ng_length, A_length, photon_max, ...)

## Task TOML format
```toml
[metadata]
experiment_name = "simple_sim"

[target]
qubit_name = "qubit1"
resonator_name = "res1"
coupling_name = "q1_r1_coupling"
drive_name = "res1_microwave"

[time]
stop_time = 4000
period_multiplier = 50

[sweep]
ng_length = 184
A_length = 41
photon_max = 1000
```
"""
function load_mist_sweep_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    target_sec = task["target"]
    qubit     = dev.components[Symbol(target_sec["qubit_name"])]
    resonator = dev.components[Symbol(target_sec["resonator_name"])]
    coupling  = dev.interactions[Symbol(target_sec["coupling_name"])]
    drive     = dev.drives[Symbol(target_sec["drive_name"])]

    time_params = if haskey(task, "time")
        _dict_to_namedtuple(task["time"])
    else
        nothing
    end

    sweep_params = if haskey(task, "sweep")
        _dict_to_namedtuple(task["sweep"])
    else
        nothing
    end

    return (; metadata, qubit, resonator, coupling, drive, time=time_params, sweep=sweep_params)
end

"""
    load_propagator_config(device_path, task_path) → NamedTuple

Load a Floquet propagator task. Returns:
- `metadata`, `qubit`, `resonator`, `coupling`, `drive`
- `propagator`: (n_steps, coeff_step, ...)

## Task TOML format
```toml
[metadata]
experiment_name = "propagator_spectrum"

[target]
qubit_name = "qubit1"
resonator_name = "res1"
coupling_name = "q1_r1_coupling"
drive_name = "res1_microwave"

[sweep]
coeff_step = 0.0628

[propagator]
n_steps = 1000
```
"""
function load_propagator_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    target_sec = task["target"]
    qubit     = dev.components[Symbol(target_sec["qubit_name"])]
    resonator = dev.components[Symbol(target_sec["resonator_name"])]
    coupling  = dev.interactions[Symbol(target_sec["coupling_name"])]
    drive     = dev.drives[Symbol(target_sec["drive_name"])]

    prop_params = Dict{Symbol,Any}()
    for section_name in ("sweep", "propagator")
        if haskey(task, section_name)
            for (k, v) in task[section_name]
                prop_params[Symbol(k)] = v
            end
        end
    end
    propagator = NamedTuple{Tuple(keys(prop_params))}(Tuple(values(prop_params)))

    return (; metadata, qubit, resonator, coupling, drive, propagator)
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
