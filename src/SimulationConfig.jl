module SimulationConfig

using TOML

export load_device_config, load_eigenstate_config, load_mist_config, load_readout_config
export load_qr_coupling_config
export load_qq_coupling_config
export load_transmon_spectrum_config, load_duffing_to_transmon_config
export load_coupled_dynamics_config
export load_tuned_dynamics_config
export load_parametric_config
export load_parametric_2q1c_config
export load_floquet_hybridization_config
export expand_sweep, expand_repeat_windows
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

"""
    _require_component(dev, name::String) → entry

Look up a device component by name, raising a clear error (instead of a bare
`KeyError`) when it is absent.
"""
function _require_component(dev, name::String)
    (dev.components !== nothing && haskey(dev.components, Symbol(name))) ||
        error("device has no component named \"$name\"")
    return dev.components[Symbol(name)]
end

"""
    _require_interaction(dev, name::String) → entry

Look up a device interaction by name, raising a clear error (instead of a bare
`KeyError`) when it is absent.
"""
function _require_interaction(dev, name::String)
    (dev.interactions !== nothing && haskey(dev.interactions, Symbol(name))) ||
        error("device has no interaction named \"$name\"")
    return dev.interactions[Symbol(name)]
end

"""
    _require_drive(dev, name::String) → entry

Look up a device drive by name, raising a clear error (instead of a bare
`KeyError`) when it is absent.
"""
function _require_drive(dev, name::String)
    (dev.drives !== nothing && haskey(dev.drives, Symbol(name))) ||
        error("device has no drive named \"$name\"")
    return dev.drives[Symbol(name)]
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
cfg = load_eigenstate_config("studies/transmon_spectrum/example/device_config.toml",
                             "studies/transmon_spectrum/example/task_config.toml")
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
cfg = load_qr_coupling_config("studies/qr_coupling/example/device_config.toml",
                              "studies/qr_coupling/example/task_config.toml")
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
    load_qq_coupling_config(device_path, task_path) → NamedTuple

Load an undriven qubit-qubit coupling task. Returns:
- `metadata`: experiment metadata (or `nothing`)
- `qubit1`:   first transmon component (with simParams overlay)
- `qubit2`:   second transmon component (with simParams overlay)
- `coupling`: qubit-qubit interaction
- `sweep`:    optional detuning sweep `(; variable, min, max, length)`, or
              `nothing` when no `[sweep]` block is present (single nominal point)

No resonator, no drive — this is the static two-transmon Hamiltonian used to
extract the cross-Kerr (chi) and ZZ shifts. Each qubit is approximated as a
Duffing oscillator (`transmon_approx` + `build_duffing_hamiltonian`), so the
qubit `simParams` carry `n_energy_cut` (the Fock truncation / number of levels).

## Task TOML format
```toml
[metadata]
experiment_name = "qubit_qubit_coupling"

[target]
qubit1_name   = "qubit1"
qubit2_name   = "qubit2"
coupling_name = "q1_q2_coupling"

[simParams.qubit1]
n_energy_cut = 3

[simParams.qubit2]
n_energy_cut = 3

# Optional: sweep the qubit-qubit detuning Delta = omega1 - omega2.
# Omit the whole block for a single nominal operating point.
[sweep]
variable = "detuning"
min = -0.3
max = 0.3
length = 7
```

## Example
```julia
cfg = load_qq_coupling_config("studies/qq_coupling/example/device_config.toml",
                              "studies/qq_coupling/example/task_config.toml")
omega1, alpha1 = transmon_approx(cfg.qubit1.physicsParams.Ej, cfg.qubit1.physicsParams.Ec)
g = cfg.coupling.physicsParams.g
```
"""
function load_qq_coupling_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    haskey(task, "target") ||
        error("load_qq_coupling_config: task config missing [target] section")
    target_sec = task["target"]
    for key in ("qubit1_name", "qubit2_name", "coupling_name")
        haskey(target_sec, key) ||
            error("load_qq_coupling_config: [target] missing required key \"$key\"")
    end
    q1name = target_sec["qubit1_name"]
    q2name = target_sec["qubit2_name"]
    cname  = target_sec["coupling_name"]

    qubit1   = _attach_sim_params(_require_component(dev, q1name), task, q1name)
    qubit2   = _attach_sim_params(_require_component(dev, q2name), task, q2name)
    coupling = _require_interaction(dev, cname)

    for (name, comp) in ((q1name, qubit1), (q2name, qubit2))
        comp.physicsParams === nothing &&
            error("load_qq_coupling_config: qubit \"$name\" has no [physicsParams]")
        for p in (:Ec, :Ej)
            hasproperty(comp.physicsParams, p) ||
                error("load_qq_coupling_config: qubit \"$name\" requires physicsParams.$p, missing in $device_path")
        end
    end
    (coupling.physicsParams !== nothing && hasproperty(coupling.physicsParams, :g)) ||
        error("load_qq_coupling_config: coupling \"$cname\" requires physicsParams.g, missing in $device_path")

    # Optional detuning sweep. Absent => single nominal operating point.
    sweep = _parse_qq_sweep(task)

    return (; metadata, qubit1, qubit2, coupling, sweep)
end

# Parse the optional [sweep] block of a qq_coupling task config into
# (; variable, min, max, length), or `nothing` when absent. The only axis
# supported is `variable = "detuning"` (Delta = omega1 - omega2); the workflow
# materializes it with `range(min, max; length)`.
function _parse_qq_sweep(task::Dict)
    haskey(task, "sweep") || return nothing
    s = task["sweep"]
    variable = get(s, "variable", "detuning")
    variable == "detuning" ||
        error("load_qq_coupling_config: [sweep].variable = \"$variable\" unsupported (only \"detuning\")")
    for key in ("min", "max", "length")
        haskey(s, key) ||
            error("load_qq_coupling_config: [sweep] missing required key \"$key\"")
    end
    s["length"] isa Integer && s["length"] >= 1 ||
        error("load_qq_coupling_config: [sweep].length must be an integer >= 1")
    return (; variable, min = Float64(s["min"]), max = Float64(s["max"]),
              length = Int(s["length"]))
end

"""
    load_transmon_spectrum_config(device_path, task_path) → NamedTuple

Load a transmon eigen-spectrum sweep task. Returns:
- `metadata`:  experiment metadata (or `nothing`)
- `component`: the targeted transmon component (type, physicsParams, simParams)
- `sweep`:     spectrum sweep `(; variable, min, max, length)` with
               `variable in ("ng", "ej_ec_ratio")`, or `nothing` for a single
               nominal point (the degenerate length-1 case).

The device must supply a transmon component with physicsParams `Ec`, `Ej`, `ng`.
The workflow sweeps either the gate charge `ng` or the `Ej/Ec` ratio (holding
`Ec` fixed, `Ej = ratio*Ec`) and returns the eigen-spectrum at each point.

## Task TOML format
```toml
[metadata]
experiment_name = "transmon_spectrum"

[target]
active_component = "qubit1"

[simParams.qubit1]
n_charge_cut = 30
n_energy_cut = 12

[sweep]
variable = "ej_ec_ratio"   # or "ng"
min = 20.0
max = 120.0
length = 51
```
"""
function load_transmon_spectrum_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    haskey(task, "target") ||
        error("load_transmon_spectrum_config: task config missing [target] section")
    comp_name = task["target"]["active_component"]
    component = _attach_sim_params(_require_component(dev, comp_name), task, comp_name)

    component.physicsParams === nothing &&
        error("load_transmon_spectrum_config: component \"$comp_name\" has no [physicsParams]")
    for p in (:Ec, :Ej, :ng)
        hasproperty(component.physicsParams, p) ||
            error("load_transmon_spectrum_config: component \"$comp_name\" requires physicsParams.$p, missing in $device_path")
    end

    sweep = _parse_spectrum_sweep(task)
    return (; metadata, component, sweep)
end

# Parse the optional [sweep] block of a transmon_spectrum task into
# (; variable, min, max, length), or `nothing` when absent (single point).
# Supported axes: "ng" (gate charge) and "ej_ec_ratio" (Ej = ratio*Ec).
function _parse_spectrum_sweep(task::Dict)
    haskey(task, "sweep") || return nothing
    s = task["sweep"]
    variable = get(s, "variable", "ng")
    variable in ("ng", "ej_ec_ratio") ||
        error("load_transmon_spectrum_config: [sweep].variable = \"$variable\" unsupported (only \"ng\" or \"ej_ec_ratio\")")
    for key in ("min", "max", "length")
        haskey(s, key) ||
            error("load_transmon_spectrum_config: [sweep] missing required key \"$key\"")
    end
    s["length"] isa Integer && s["length"] >= 1 ||
        error("load_transmon_spectrum_config: [sweep].length must be an integer >= 1")
    return (; variable, min = Float64(s["min"]), max = Float64(s["max"]),
              length = Int(s["length"]))
end

"""
    load_duffing_to_transmon_config(device_path, task_path) → NamedTuple

Load a Duffing -> transmon characterization task. Returns:
- `metadata`:  experiment metadata (or `nothing`)
- `component`: the targeted Duffing-oscillator component (physicsParams
               `omega`, `alpha`; simParams `n_charge_cut`, `n_energy_cut`)
- `ng_length`: number of points on the gate-charge grid `range(0, 0.5; length)`
               (default 21), read from an optional `[ng_grid].length`.

The device supplies a Duffing oscillator `(omega, alpha)`. The workflow fits the
exact transmon `(Ej, Ec)` reproducing that `(omega, alpha)` across `ng` in
`[0, 0.5]` and compares the Duffing-model spectrum to the exact transmon spectrum
at `ng = 0` and `ng = 0.5`.

## Task TOML format
```toml
[metadata]
experiment_name = "duffing_to_transmon"

[target]
active_component = "duffing1"

[simParams.duffing1]
n_charge_cut = 20
n_energy_cut = 6

[ng_grid]
length = 21
```
"""
function load_duffing_to_transmon_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    haskey(task, "target") ||
        error("load_duffing_to_transmon_config: task config missing [target] section")
    comp_name = task["target"]["active_component"]
    component = _attach_sim_params(_require_component(dev, comp_name), task, comp_name)

    component.physicsParams === nothing &&
        error("load_duffing_to_transmon_config: component \"$comp_name\" has no [physicsParams]")
    for p in (:omega, :alpha)
        hasproperty(component.physicsParams, p) ||
            error("load_duffing_to_transmon_config: component \"$comp_name\" requires physicsParams.$p, missing in $device_path")
    end

    ng_grid = get(task, "ng_grid", Dict{String,Any}())
    ng_length = Int(get(ng_grid, "length", 21))
    ng_length >= 1 ||
        error("load_duffing_to_transmon_config: [ng_grid].length must be an integer >= 1")

    return (; metadata, component, ng_length)
end

"""
    load_coupled_dynamics_config(device_path, task_path) → NamedTuple

Load an open-system coupled-network dynamics task: an arbitrary set of qubits +
one resonator, with a schedule of (step-switched) exchange couplings. Used by the
network-dynamics studies (e.g. `switched_transfer`). Returns:

- `metadata`  : `[metadata]` block or `nothing`
- `qubits`    : ordered `Vector` of `(name::Symbol, comp)` (simParams overlaid)
- `resonator` : `(name::Symbol, comp)` (simParams overlaid)
- `couplings` : `Vector` of `(name::Symbol, entry)` for every coupling referenced
                by the schedule (`entry.target_1/target_2/physicsParams.g`)
- `schedule`  : `Vector` of `(coupling::String, t_on::Float64, t_off::Float64)`
                box windows; coupling strength comes from the device `g`
- `time`      : `(t_end, dt)` simulation time grid
- `initial`   : `(excited::Vector{String},)` qubit names prepared in |e>

Physics convention: frequencies/rates are angular (rad/ns), times in ns
(no auto-2pi conversion); qubits are treated as the truncation given by their
`[simParams].n_energy_cut` (2 for a two-level model), the resonator by `dim`.

## Task TOML format
```toml
[metadata]
experiment_name = "q1_to_q3_transfer"

[target]
qubits    = ["q1", "q2", "q3"]
resonator = "r2"

[simParams.q1]
n_energy_cut = 2          # ... q2, q3 likewise
[simParams.r2]
dim = 4

[initial]
excited = ["q1"]          # prepared in |e>

[time]
t_end = 40.0
dt    = 0.05

[[schedule]]              # sequential box windows; g taken from the device
coupling = "q1_q2"
t_on  = 0.0
t_off = 12.5

[[schedule]]
coupling = "q2_q3"
t_on  = 12.5
t_off = 25.0
```
"""
function load_coupled_dynamics_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    haskey(task, "target") ||
        error("load_coupled_dynamics_config: task config missing [target] section")
    tgt = task["target"]
    haskey(tgt, "qubits")    || error("load_coupled_dynamics_config: [target] missing 'qubits'")
    haskey(tgt, "resonator") || error("load_coupled_dynamics_config: [target] missing 'resonator'")
    qnames = String.(tgt["qubits"])
    rname  = String(tgt["resonator"])

    qubits = [(; name = Symbol(q),
                 comp = _attach_sim_params(_require_component(dev, q), task, q))
              for q in qnames]
    resonator = (; name = Symbol(rname),
                   comp = _attach_sim_params(_require_component(dev, rname), task, rname))

    haskey(task, "schedule") ||
        error("load_coupled_dynamics_config: missing [[schedule]] entries")
    raw = task["schedule"]
    raw isa AbstractVector ||
        error("load_coupled_dynamics_config: schedule must be an array of tables ([[schedule]])")
    schedule = NamedTuple[]
    for (i, s) in enumerate(raw)
        for k in ("coupling", "t_on", "t_off")
            haskey(s, k) || error("load_coupled_dynamics_config: schedule entry $i missing \"$k\"")
        end
        push!(schedule, (; coupling = String(s["coupling"]),
                           t_on = Float64(s["t_on"]), t_off = Float64(s["t_off"])))
    end

    cnames = unique(String[s.coupling for s in schedule])
    couplings = [(; name = Symbol(c), entry = _require_interaction(dev, c)) for c in cnames]

    # --- validation (clear errors, not bare KeyErrors) ---
    for q in qubits
        (q.comp.physicsParams !== nothing && hasproperty(q.comp.physicsParams, :omega)) ||
            error("load_coupled_dynamics_config: qubit \"$(q.name)\" requires physicsParams.omega, missing in $device_path")
    end
    (resonator.comp.physicsParams !== nothing && hasproperty(resonator.comp.physicsParams, :omega)) ||
        error("load_coupled_dynamics_config: resonator \"$(resonator.name)\" requires physicsParams.omega, missing in $device_path")
    for c in couplings
        (c.entry.physicsParams !== nothing && hasproperty(c.entry.physicsParams, :g)) ||
            error("load_coupled_dynamics_config: coupling \"$(c.name)\" requires physicsParams.g, missing in $device_path")
    end

    haskey(task, "time") || error("load_coupled_dynamics_config: missing [time] section")
    tm = task["time"]
    time = (t_end = Float64(tm["t_end"]), dt = Float64(tm["dt"]))

    excited = haskey(task, "initial") ? String.(get(task["initial"], "excited", String[])) : String[]
    initial = (; excited)

    return (; metadata, qubits, resonator, couplings, schedule, time, initial)
end

"""
    load_tuned_dynamics_config(device_path, task_path) → NamedTuple

Load an open-system tuned-frequency dynamics task: an arbitrary set of qubits +
one resonator, with CONSTANT (always-on) exchange couplings and a TIME-DEPENDENT
per-qubit eigenfrequency schedule. The inverse of `load_coupled_dynamics_config`
(constant frequencies + switched couplings). Used by `tuned_transfer`. Returns:

- `metadata`  : `[metadata]` block or `nothing`
- `qubits`    : ordered `Vector` of `(name::Symbol, comp)` (simParams overlaid)
- `resonator` : `(name::Symbol, comp)` (simParams overlaid)
- `couplings` : `Vector` of `(name::Symbol, entry)` for every device interaction
                whose BOTH `target_1`/`target_2` are selected elements (the
                constant coupling backbone; `entry.physicsParams.g`)
- `frequency` : `(mode::String, step, sine, snapshots, repeat)` where `mode` is
                `"step"` or `"sine"`; the active schedule field is a `Vector`, the
                other is `nothing`:
                - `step`      : `(qubit::Symbol, t_on, t_off, omega)` piecewise-constant windows
                - `sine`      : `(qubit::Symbol, A, omega_m, phi)` sinusoidal modulation
                - `snapshots` : `Vector` of `(op, qubit, t_on, t_off, omega, snapshot_t)`
                                per-operation boundary records, non-empty only when a
                                `[frequency.repeat]` block is present (empty otherwise)
                - `repeat`    : structured `[frequency.repeat]` spec
                                `(qubit, count, t_start, width, period, omega_grid)`
                                or `nothing`. `omega_grid` is a length-1 `Vector` for a
                                scalar `omega`, or the materialised grid for an
                                `omega = { min, max, length }` sweep.
- `time`      : `(t_end, dt)` simulation time grid
- `initial`   : `(excited::Vector{String},)` qubit names prepared in |e>
- `collect`   : `(states::Bool, at::String)` from `[collect]`, or `nothing`. `at` is
                `"t_off"` (snapshot at end of each tune window) or `"period_end"` (end
                of the following park). `states` requests full density matrices per op.

## Compact N-identical-operations sugar (`[frequency.repeat]`)

A `[frequency.repeat]` block (step mode only) expands, in the loader, into `count`
ordinary step windows on one qubit -- so the build code and the per-qubit
non-overlap validator are unchanged. Operation `k` occupies
`[t_start + (k-1)*period, t_start + (k-1)*period + width)`, all at `omega`. It may
coexist with explicit `[[frequency.step]]` windows for spectator qubits. `omega`
may be a scalar or a `{ min, max, length }` grid (the study's `omega` sweep axis).
See `expand_repeat_windows`.

Physics convention: frequencies/rates are angular (rad/ns), times in ns (no
auto-2pi conversion) — so `omega`, `A`, `omega_m`, and each coupling `g` are all
angular. Qubits are 2-level; the resonator uses `dim` from `[simParams]`.

## Task TOML format
```toml
[target]
qubits    = ["q1", "qe", "q3"]
resonator = "re"

[simParams.re]
dim = 4

[initial]
excited = ["q1"]

[time]
t_end = 30.0
dt    = 0.05

[frequency]
mode = "step"                 # "step" | "sine"

[[frequency.step]]            # mode = "step": piecewise-constant windows
qubit = "q1"
t_on  = 0.0
t_off = 12.5
omega = 31.415927            # tune q1 into resonance with hub qe

# [[frequency.sine]]         # mode = "sine": omega(t) = omega0 + A cos(omega_m t + phi)
# qubit   = "q1"
# A       = 11.309734
# omega_m = 6.283185
# phi     = 0.0

# [frequency.repeat]         # N identical operations (two knobs: omega + count)
# qubit   = "q1"
# omega   = 31.415927        # scalar, or { min = .., max = .., length = .. } to sweep
# count   = 3                # operation number N
# t_start = 200.0
# width   = 64.0             # t_off = t_on + width
# period  = 80.0             # op spacing; park gap = period - width

# [collect]                  # optional per-operation state collection
# states = true              # also store density matrices per op (else populations only)
# at     = "t_off"           # "t_off" | "period_end"
```
"""
function load_tuned_dynamics_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    haskey(task, "target") ||
        error("load_tuned_dynamics_config: task config missing [target] section")
    tgt = task["target"]
    haskey(tgt, "qubits")    || error("load_tuned_dynamics_config: [target] missing 'qubits'")
    haskey(tgt, "resonator") || error("load_tuned_dynamics_config: [target] missing 'resonator'")
    qnames = String.(tgt["qubits"])
    rname  = String(tgt["resonator"])

    qubits = [(; name = Symbol(q),
                 comp = _attach_sim_params(_require_component(dev, q), task, q))
              for q in qnames]
    resonator = (; name = Symbol(rname),
                   comp = _attach_sim_params(_require_component(dev, rname), task, rname))

    # --- constant coupling backbone: every two-target interaction among the
    #     selected elements (the two-target guard skips single-target waveguide
    #     / drive entries). `type` is not consulted (mirrors switched_transfer). ---
    elem_names = Set(Symbol.([qnames; rname]))
    couplings = NamedTuple[]
    if dev.interactions !== nothing
        for cname in keys(dev.interactions)
            e = dev.interactions[cname]
            (hasproperty(e, :target_1) && hasproperty(e, :target_2)) || continue
            (Symbol(e.target_1) in elem_names && Symbol(e.target_2) in elem_names) || continue
            push!(couplings, (; name = cname, entry = e))
        end
    end
    isempty(couplings) &&
        error("load_tuned_dynamics_config: no couplings found among selected elements " *
              "$(sort(collect(elem_names))) in $device_path")

    # --- frequency schedule ---
    haskey(task, "frequency") ||
        error("load_tuned_dynamics_config: missing [frequency] section")
    fsec = task["frequency"]
    mode = String(get(fsec, "mode", ""))
    mode in ("step", "sine") ||
        error("load_tuned_dynamics_config: [frequency].mode must be \"step\" or \"sine\"; got \"$mode\"")

    qset = Set(Symbol.(qnames))

    # --- optional per-operation state collection ([collect]) ---
    coll = nothing
    if haskey(task, "collect")
        c  = task["collect"]
        at = String(get(c, "at", "t_off"))
        at in ("t_off", "period_end") ||
            error("load_tuned_dynamics_config: [collect].at must be \"t_off\" or \"period_end\"; got \"$at\"")
        coll = (; states = Bool(get(c, "states", true)), at = at)
    end
    snap_at = coll === nothing ? "t_off" : coll.at

    step       = nothing
    sine       = nothing
    snapshots  = NamedTuple[]     # per-operation boundary records (empty unless a repeat block)
    repeatspec = nothing          # structured [frequency.repeat] spec (carries omega_grid) or nothing
    if mode == "step"
        step = NamedTuple[]
        # explicit windows (unchanged form) -- now OPTIONAL when [frequency.repeat] is present
        if haskey(fsec, "step")
            raw = fsec["step"]
            raw isa AbstractVector ||
                error("load_tuned_dynamics_config: [frequency.step] must be an array of tables ([[frequency.step]])")
            isempty(raw) && error("load_tuned_dynamics_config: [[frequency.step]] is empty")
            for (i, s) in enumerate(raw)
                for k in ("qubit", "t_on", "t_off", "omega")
                    haskey(s, k) || error("load_tuned_dynamics_config: [[frequency.step]] entry $i missing \"$k\"")
                end
                q = Symbol(s["qubit"])
                q in qset ||
                    error("load_tuned_dynamics_config: [[frequency.step]] entry $i qubit \"$(s["qubit"])\" is not in [target].qubits")
                ton = Float64(s["t_on"]); toff = Float64(s["t_off"])
                ton < toff ||
                    error("load_tuned_dynamics_config: [[frequency.step]] entry $i requires t_on < t_off (got $ton, $toff)")
                push!(step, (; qubit = q, t_on = ton, t_off = toff, omega = Float64(s["omega"])))
            end
        end
        # compact N-identical-operations sugar: lower [frequency.repeat] into step windows.
        # The two control knobs are `omega` (tune-to frequency per operation) and `count` (N).
        if haskey(fsec, "repeat")
            rep = fsec["repeat"]
            rep isa AbstractDict ||
                error("load_tuned_dynamics_config: [frequency.repeat] must be a table")
            for k in ("qubit", "omega", "count", "t_start", "width")
                haskey(rep, k) ||
                    error("load_tuned_dynamics_config: [frequency.repeat] missing \"$k\"")
            end
            rq = Symbol(rep["qubit"])
            rq in qset ||
                error("load_tuned_dynamics_config: [frequency.repeat].qubit \"$(rep["qubit"])\" is not in [target].qubits")
            rcount = Int(rep["count"])
            rcount >= 1 || error("load_tuned_dynamics_config: [frequency.repeat].count must be >= 1 (got $rcount)")
            rt0 = Float64(rep["t_start"]); rw = Float64(rep["width"])
            rw > 0 || error("load_tuned_dynamics_config: [frequency.repeat].width must be > 0 (got $rw)")
            rper = Float64(get(rep, "period", rw))
            rper >= rw ||
                error("load_tuned_dynamics_config: [frequency.repeat].period ($rper) must be >= width ($rw)")
            # omega: scalar, OR an inline-table grid { min, max, length } (MIST sweep form)
            om = rep["omega"]
            omega_grid = if om isa AbstractDict
                for k in ("min", "max", "length")
                    haskey(om, k) ||
                        error("load_tuned_dynamics_config: [frequency.repeat].omega grid missing \"$k\"")
                end
                Int(om["length"]) >= 1 ||
                    error("load_tuned_dynamics_config: [frequency.repeat].omega.length must be >= 1")
                collect(Float64, range(Float64(om["min"]), Float64(om["max"]); length = Int(om["length"])))
            else
                [Float64(om)]
            end
            repeatspec = (; qubit = rq, count = rcount, t_start = rt0,
                            width = rw, period = rper, omega_grid)
            exp = expand_repeat_windows(repeatspec, omega_grid[1]; at = snap_at)  # representative omega
            append!(step, exp.windows)
            append!(snapshots, exp.snapshots)
        end
        isempty(step) &&
            error("load_tuned_dynamics_config: [frequency].mode = \"step\" requires " *
                  "[[frequency.step]] entries and/or a [frequency.repeat] block")
        # per-qubit windows must not overlap (the build closure is first-match-wins); runs over
        # the MERGED explicit+repeat list, so it also guards collisions between the two forms.
        for q in qset
            wins = sort([w for w in step if w.qubit == q]; by = w -> w.t_on)
            for i in 2:length(wins)
                wins[i - 1].t_off <= wins[i].t_on ||
                    error("load_tuned_dynamics_config: overlapping [[frequency.step]] windows for qubit " *
                          "\"$q\" ([$(wins[i-1].t_on), $(wins[i-1].t_off)) and [$(wins[i].t_on), $(wins[i].t_off)))")
            end
        end
    else # sine
        haskey(fsec, "sine") ||
            error("load_tuned_dynamics_config: [frequency].mode = \"sine\" requires [[frequency.sine]] entries")
        raw = fsec["sine"]
        raw isa AbstractVector ||
            error("load_tuned_dynamics_config: [frequency.sine] must be an array of tables ([[frequency.sine]])")
        isempty(raw) && error("load_tuned_dynamics_config: [[frequency.sine]] is empty")
        sine = NamedTuple[]
        for (i, s) in enumerate(raw)
            for k in ("qubit", "A", "omega_m")
                haskey(s, k) || error("load_tuned_dynamics_config: [[frequency.sine]] entry $i missing \"$k\"")
            end
            q = Symbol(s["qubit"])
            q in qset ||
                error("load_tuned_dynamics_config: [[frequency.sine]] entry $i qubit \"$(s["qubit"])\" is not in [target].qubits")
            push!(sine, (; qubit = q, A = Float64(s["A"]), omega_m = Float64(s["omega_m"]),
                           phi = Float64(get(s, "phi", 0.0))))
        end
    end
    frequency = (; mode, step, sine, snapshots, repeat = repeatspec)

    # --- validation (clear errors, not bare KeyErrors) ---
    for q in qubits
        (q.comp.physicsParams !== nothing && hasproperty(q.comp.physicsParams, :omega)) ||
            error("load_tuned_dynamics_config: qubit \"$(q.name)\" requires physicsParams.omega, missing in $device_path")
    end
    (resonator.comp.physicsParams !== nothing && hasproperty(resonator.comp.physicsParams, :omega)) ||
        error("load_tuned_dynamics_config: resonator \"$(resonator.name)\" requires physicsParams.omega, missing in $device_path")
    for c in couplings
        (c.entry.physicsParams !== nothing && hasproperty(c.entry.physicsParams, :g)) ||
            error("load_tuned_dynamics_config: coupling \"$(c.name)\" requires physicsParams.g, missing in $device_path")
    end

    haskey(task, "time") || error("load_tuned_dynamics_config: missing [time] section")
    tm = task["time"]
    time = (t_end = Float64(tm["t_end"]), dt = Float64(tm["dt"]))

    # every per-operation snapshot must land inside the integration span
    for s in snapshots
        s.snapshot_t <= time.t_end + 1e-9 ||
            error("load_tuned_dynamics_config: operation $(s.op) snapshot time $(s.snapshot_t) " *
                  "exceeds [time].t_end = $(time.t_end); raise t_end to cover the schedule")
    end

    excited = haskey(task, "initial") ? String.(get(task["initial"], "excited", String[])) : String[]
    initial = (; excited)

    return (; metadata, qubits, resonator, couplings, frequency, time, initial, collect = coll)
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
    load_mist_config(device_path, task_path) → NamedTuple

Loader for the MIST task schema used by the unified MIST orchestrator
(grid + list sweeps with checkpointing).

Returns a NamedTuple with fields:

- `metadata`  : `[metadata]` block (`experiment_name`, ...) or `nothing`
- `qubit, resonator, coupling, drive, waveguide` : device components,
  with `[simParams.<name>]` overlays applied
- `floquet`   : `(method, M_replicas, n_steps, reference, charge_amp_step)`
                where `M_replicas` / `n_steps` may be `nothing` when not
                relevant to `method`
- `pulse`     : flat NamedTuple ready to splat into `PulseShapeParams`,
                or `nothing` if `[pulse]` is absent (caller falls back to
                a constant drive)
- `photon`    : `(shape, ti, Du, rise, slope)` when the intracavity photon
                number n(t) is given directly (`[photon]`), else `nothing`.
                `slope` is `nothing` unless the ramp is set by rate. Mutually
                exclusive with `[pulse]`.
- `time`      : `(stop_time, period_multiplier)`
- `sweep`     : `(mode, overwrite_policy, level_key, grid, list)` — exactly
                one of `grid` / `list` is non-`nothing`, matching `mode`.
                `level_key` names the second axis: `:transmission_amp`
                (drive coefficient epsilon, GHz; n(t) solved from the drive)
                or `:n_photon` (plateau photon number; requires `[photon]`)

## Task TOML format
```toml
[metadata]
experiment_name = "paper_q1_three_step_sweep"

[target]
qubit_name     = "qubit1"
resonator_name = "res1"
coupling_name  = "q1_r1_coupling"
drive_name     = "res1_microwave"

[simParams.qubit1]
n_charge_cut = 30
n_energy_cut = 12

[floquet]
method          = "propagator"   # "propagator" | "Shirley"
M_replicas      = 12             # Shirley only (optional)
n_steps         = 1000           # propagator only (optional)
reference       = "adiabatic"    # "adiabatic" | "bare", or array e.g. ["adiabatic", "bare"]
charge_amp_step = 0.0628         # GHz

[pulse]                          # Optional; if absent → constant drive
shape            = "ThreeStep"
phase_correction = false
  [pulse.timing]
  time = 6000; ti = 0; Du = 4000
  first_step_Du = 800; third_step_Du = 800
  samples_per_ns = 10

[time]
stop_time         = 6000
period_multiplier = 50

[sweep]
mode             = "grid"        # "grid" | "list"
overwrite_policy = "ask"         # "ask" | "skip" | "force"

  [sweep.grid]
  n_g              = { min = 0.0, max = 0.5, length = 92 }
  transmission_amp = { min = 0.0, max = 0.05, length = 20 }

  [[sweep.list]]
  n_g = 0.0;  transmission_amp = 0.0

  [[sweep.list]]
  n_g = 0.25; transmission_amp = 0.03
```

To give the photon number directly instead of solving it from the drive,
replace `[pulse]` with `[photon]` and sweep `n_photon` in place of
`transmission_amp`. n(t) is then `n_photon` on `ti <= t < ti + Du` and 0
elsewhere, the same for both initial states; the window is
`[time].stop_time`. Edges are instantaneous unless `rise > 0`: then n(t)
ramps linearly 0 -> `n_photon` over `[ti, ti + rise]` and back to 0 over
`[ti + Du, ti + Du + rise]`, so `Du` stays the width at half height.
`slope` (photons/ns) in place of `rise` fixes the ramp rate instead: each
point ramps over `rise = n_photon / slope`, so larger plateaus ramp longer.
```toml
[photon]
shape = "Square"                 # only "Square"
ti    = 0                        # turn-on start (ns)
Du    = 4000                     # width at half height (ns)
rise  = 10                       # optional linear ramp of n(t) per edge (ns); default 0
# slope = 333.3                  # or: ramp rate (photons/ns), rise = n_photon / slope

[sweep.grid]
n_g      = { min = 0.0, max = 0.5, length = 92 }
n_photon = { min = 0.0, max = 100.0, length = 21 }
```
"""
function _parse_floquet_reference(raw)
    refs = if raw isa AbstractString
        String[String(raw)]
    elseif raw isa AbstractVector
        String[String(r) for r in raw]
    else
        error("load_mist_config: floquet.reference must be a string or array of strings; got $(typeof(raw))")
    end
    isempty(refs) && error("load_mist_config: floquet.reference must not be empty")
    allowed = ("adiabatic", "bare")
    for r in refs
        r in allowed ||
            error("load_mist_config: floquet.reference entries must be \"adiabatic\" or \"bare\"; got \"$r\"")
    end
    return unique(refs)
end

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

    # --- [floquet] ---
    haskey(task, "floquet") || error("load_mist_config: missing required [floquet] section")
    f = task["floquet"]
    method     = String(f["method"])
    method in ("propagator", "Shirley") ||
        error("load_mist_config: floquet.method must be \"propagator\" or \"Shirley\"; got \"$method\"")
    reference  = _parse_floquet_reference(get(f, "reference", "adiabatic"))
    haskey(f, "charge_amp_step") ||
        error("load_mist_config: missing required floquet.charge_amp_step")
    floquet = (
        method          = method,
        reference       = reference,
        charge_amp_step = Float64(f["charge_amp_step"]),
        M_replicas      = haskey(f, "M_replicas") ? Int(f["M_replicas"])  : nothing,
        n_steps         = haskey(f, "n_steps")    ? Int(f["n_steps"])     : nothing,
    )

    # --- [pulse] (optional) ---
    pulse = if haskey(task, "pulse")
        ps = task["pulse"]
        timing = get(ps, "timing", Dict{String,Any}())
        d = Dict{Symbol,Any}()
        # `shape` in TOML maps to `pulse_shape` kwarg of PulseShapeParams.
        if haskey(ps, "shape")
            d[:pulse_shape] = ps["shape"]
        elseif haskey(ps, "pulse_shape")
            d[:pulse_shape] = ps["pulse_shape"]
        end
        if haskey(ps, "phase_correction")
            d[:phase_correction] = ps["phase_correction"]
        end
        for (k, v) in timing
            d[Symbol(k)] = v
        end
        NamedTuple{Tuple(keys(d))}(Tuple(values(d)))
    else
        nothing
    end

    # --- [photon] (optional; n(t) given directly, mutually exclusive with [pulse]) ---
    photon = if haskey(task, "photon")
        pulse === nothing ||
            error("load_mist_config: [photon] and [pulse] are mutually exclusive " *
                  "(n(t) is either given directly or solved from the drive)")
        ph = task["photon"]
        shape = String(get(ph, "shape", ""))
        shape == "Square" ||
            error("load_mist_config: photon.shape must be \"Square\"; got \"$shape\"")
        (haskey(ph, "ti") && haskey(ph, "Du")) ||
            error("load_mist_config: [photon] requires ti and Du (ns)")
        ti, Du = Float64(ph["ti"]), Float64(ph["Du"])
        (ti >= 0 && Du > 0) ||
            error("load_mist_config: [photon] needs ti >= 0 and Du > 0; got ti = $ti, Du = $Du")
        (haskey(ph, "rise") && haskey(ph, "slope")) &&
            error("load_mist_config: [photon] takes rise (fixed ramp time) or slope " *
                  "(fixed ramp rate), not both")
        rise  = Float64(get(ph, "rise", 0.0))
        slope = haskey(ph, "slope") ? Float64(ph["slope"]) : nothing
        0 <= rise <= Du ||
            error("load_mist_config: [photon] needs 0 <= rise <= Du; got rise = $rise, Du = $Du")
        slope === nothing || slope > 0 ||
            error("load_mist_config: [photon] needs slope > 0 (photons/ns); got $slope")
        (shape = shape, ti = ti, Du = Du, rise = rise, slope = slope)
    else
        nothing
    end

    # --- [time] ---
    haskey(task, "time") || error("load_mist_config: missing required [time] section")
    time_params = _dict_to_namedtuple(task["time"])
    # Samples are taken every period_multiplier drive periods; the projection onto
    # the t = 0 Floquet modes is only valid at whole multiples of the period.
    pm = get(task["time"], "period_multiplier", nothing)
    (pm isa Real && pm > 0 && isinteger(pm)) ||
        error("load_mist_config: [time].period_multiplier must be a positive integer " *
              "(got $(repr(pm))): the Floquet projection is only valid at times that " *
              "are whole multiples of the drive period")

    # --- [sweep] ---
    haskey(task, "sweep") || error("load_mist_config: missing required [sweep] section")
    level_key = photon === nothing ? :transmission_amp : :n_photon
    sweep = _parse_sweep_section(task["sweep"], level_key)

    # A slope ramp lasts n_photon / slope: the largest swept n_photon must fit in Du.
    if photon !== nothing && photon.slope !== nothing
        n_max = maximum(p.n_photon for p in expand_sweep(sweep))
        n_max / photon.slope <= photon.Du ||
            error("load_mist_config: [photon] slope = $(photon.slope) photons/ns ramps " *
                  "n_photon = $n_max in $(n_max / photon.slope) ns, longer than Du = $(photon.Du)")
    end

    return (; metadata, qubit, resonator, coupling, drive, waveguide,
              floquet, pulse, photon, time = time_params, sweep)
end

"""
    load_floquet_hybridization_config(device_path, task_path) → NamedTuple

Loader for the `floquet_hybridization` study: driven-transmon Floquet
spectrum + computational-state hybridization vs charge drive amplitude
(no time evolution). Required device parameters: transmon qubit
(`Ec`, `Ej`, `ng`) + drive (`omega_d`).

Returns a NamedTuple with fields:

- `metadata` : `[metadata]` block or `nothing`
- `qubit`    : transmon component with `[simParams.<name>]` overlay applied
- `drive`    : drive component (`omega_d` is the only parameter used)
- `floquet`  : `(method, reference, charge_amp_step, charge_amp_max,
                M_replicas, n_steps)`
- `sweep`    : `(n_g, ej_ec_ratio)` from the optional `[sweep]` section, or
               `nothing` (caller falls back to the device qubit's `ng`).
               `n_g` is a `Vector{Float64}`; `ej_ec_ratio` is a
               `Vector{Float64}` or `nothing` when the axis is absent (the
               caller substitutes the device's own `Ej/Ec`). Each axis accepts
               a scalar, an array, or a `{min, max, length}` table.

## Task TOML format
```toml
[metadata]
experiment_name = "hybridization_scan"

[target]
qubit_name = "qubit1"
drive_name = "res1_microwave"

[simParams.qubit1]
n_charge_cut = 30
n_energy_cut = 12

[floquet]
method          = "propagator"   # only "propagator" is supported
reference       = ["adiabatic", "bare"]
charge_amp_step = 0.05           # GHz (charge drive amp zeta grid step)
charge_amp_max  = 5.0            # GHz (grid stop; grid always starts at 0)

[sweep]                          # optional; default: device qubit ng
n_g = [0.0, 0.25]                # scalar / array / {min,max,length}
# Optional second axis: Ej = ratio * Ec (Ec held fixed, as in experiment).
# Omit it to stay at the device's own Ej/Ec.
ej_ec_ratio = { min = 20.0, max = 80.0, length = 41 }
```
The two axes form a Cartesian grid; the workflow sweeps the charge drive
amplitude at every `(n_g, ej_ec_ratio)` point.
"""
function load_floquet_hybridization_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    haskey(task, "target") ||
        error("load_floquet_hybridization_config: missing required [target] section")
    target_sec = task["target"]
    for key in ("qubit_name", "drive_name")
        haskey(target_sec, key) ||
            error("load_floquet_hybridization_config: missing required target.$key")
    end
    qname = target_sec["qubit_name"]
    qubit = _attach_sim_params(_require_component(dev, qname), task, qname)
    drive = _require_drive(dev, target_sec["drive_name"])

    # --- [floquet] ---
    haskey(task, "floquet") ||
        error("load_floquet_hybridization_config: missing required [floquet] section")
    f = task["floquet"]
    method = String(get(f, "method", "propagator"))
    method in ("propagator", "Shirley") ||
        error("load_floquet_hybridization_config: floquet.method must be " *
              "\"propagator\" or \"Shirley\"; got \"$method\"")
    reference = _parse_floquet_reference(get(f, "reference", "adiabatic"))
    for key in ("charge_amp_step", "charge_amp_max")
        haskey(f, key) ||
            error("load_floquet_hybridization_config: missing required floquet.$key")
    end
    floquet = (
        method          = method,
        reference       = reference,
        charge_amp_step = Float64(f["charge_amp_step"]),
        charge_amp_max  = Float64(f["charge_amp_max"]),
        M_replicas      = haskey(f, "M_replicas") ? Int(f["M_replicas"])  : nothing,
        n_steps         = haskey(f, "n_steps")    ? Int(f["n_steps"])     : nothing,
    )

    # --- [sweep] (optional; n_g and/or ej_ec_ratio axes) ---
    sweep = if haskey(task, "sweep")
        sw = task["sweep"]
        haskey(sw, "n_g") ||
            error("load_floquet_hybridization_config: [sweep] requires an n_g " *
                  "value, array, or {min, max, length} table")
        # `ej_ec_ratio` is optional. It is left as `nothing` when absent rather
        # than defaulted here, because deriving the device's own Ej/Ec needs
        # `Ec` -- and this module is deliberately physics-free. The workflow
        # substitutes the device ratio.
        (; n_g          = _axis_values(sw["n_g"], "sweep.n_g"),
           ej_ec_ratio  = haskey(sw, "ej_ec_ratio") ?
                          _axis_values(sw["ej_ec_ratio"], "sweep.ej_ec_ratio") :
                          nothing)
    else
        nothing
    end

    return (; metadata, qubit, drive, floquet, sweep)
end

# Materialize one sweep axis into explicit values. Accepts a bare scalar, an
# array, or a `{min, max, length}` table -- the latter two via the shared
# `_parse_axis` / `_materialize_axis` helpers also used by the mist grid sweep.
function _axis_values(spec, name::AbstractString)
    vals = if spec isa Dict || spec isa AbstractVector
        _materialize_axis(_parse_axis(spec))
    elseif spec isa Real
        Float64[Float64(spec)]
    else
        error("load_floquet_hybridization_config: $name must be a number, an " *
              "array, or a {min, max, length} table; got $(typeof(spec))")
    end
    isempty(vals) && error("load_floquet_hybridization_config: $name must not be empty")
    return collect(Float64, vals)
end

"""
    _parse_sweep_section(sw::Dict, level_key::Symbol) → NamedTuple

Internal helper: validate and shape the `[sweep]` section into
`(mode, overwrite_policy, level_key, grid, list)`. `level_key` is the name
of the second axis next to `n_g`: `:transmission_amp` (n(t) solved from the
drive) or `:n_photon` (n(t) given by `[photon]`).
"""
function _parse_sweep_section(sw::Dict, level_key::Symbol)
    mode = String(get(sw, "mode", "grid"))
    mode in ("grid", "list") ||
        error("sweep.mode must be \"grid\" or \"list\"; got \"$mode\"")

    overwrite_policy = String(get(sw, "overwrite_policy", "ask"))
    overwrite_policy in ("ask", "skip", "force") ||
        error("sweep.overwrite_policy must be \"ask\", \"skip\", or \"force\"; got \"$overwrite_policy\"")

    lk = String(level_key)
    other, why = level_key == :n_photon ?
        ("transmission_amp", "[photon] is set, so the second axis is n_photon") :
        ("n_photon", "n_photon needs a [photon] block; without it the second axis is transmission_amp")

    grid = nothing
    list = nothing

    if mode == "grid"
        haskey(sw, "grid") || error("sweep.mode = \"grid\" requires [sweep.grid] section")
        g = sw["grid"]
        haskey(g, other)  && error("sweep.grid: unexpected $other axis ($why)")
        haskey(g, "n_g")  || error("sweep.grid: missing n_g axis")
        haskey(g, lk)     || error("sweep.grid: missing $lk axis")
        level_axis = _parse_axis(g[lk])
        level_key == :n_photon && _check_nonnegative_axis(level_axis, "sweep.grid.n_photon")
        grid = NamedTuple{(:n_g, level_key)}((_parse_axis(g["n_g"]), level_axis))
    else  # list
        haskey(sw, "list") || error("sweep.mode = \"list\" requires [[sweep.list]] entries")
        raw = sw["list"]
        raw isa AbstractVector || error("sweep.list must be an array of tables ([[sweep.list]])")
        pts = NamedTuple{(:n_g, level_key), Tuple{Float64, Float64}}[]
        for (i, p) in enumerate(raw)
            haskey(p, other) && error("sweep.list entry $i: unexpected $other ($why)")
            haskey(p, "n_g") || error("sweep.list entry $i: missing n_g")
            haskey(p, lk)    || error("sweep.list entry $i: missing $lk")
            level = Float64(p[lk])
            level_key == :n_photon && level < 0 &&
                error("sweep.list entry $i: n_photon must be >= 0; got $level")
            push!(pts, NamedTuple{(:n_g, level_key)}((Float64(p["n_g"]), level)))
        end
        list = pts
    end

    return (; mode, overwrite_policy, level_key, grid, list)
end

function _check_nonnegative_axis(ax, name)
    vals = ax.kind == :range ? (ax.min, ax.max) : ax.values
    all(>=(0), vals) || error("$name must be >= 0; got $vals")
end

"""
    _parse_axis(spec) → NamedTuple

Parse a single sweep axis. Accepts either an inline table
`{ min = 0.0, max = 0.5, length = 92 }` or an explicit array
of values `[0.0, 0.1, 0.2]` (TOML inline arrays also acceptable).
Returns `(min, max, length)` for a range, or `(values,)` for explicit.
"""
function _parse_axis(spec)
    if spec isa Dict
        haskey(spec, "min")    || error("axis spec: missing 'min'")
        haskey(spec, "max")    || error("axis spec: missing 'max'")
        haskey(spec, "length") || error("axis spec: missing 'length'")
        return (kind = :range,
                min    = Float64(spec["min"]),
                max    = Float64(spec["max"]),
                length = Int(spec["length"]))
    elseif spec isa AbstractVector
        return (kind = :values, values = collect(Float64, spec))
    else
        error("axis spec must be a table {min,max,length} or an array of values; got $(typeof(spec))")
    end
end

"""
    expand_sweep(sweep) → Vector{NamedTuple}

Materialize the `(n_g, <level>)` points implied by `sweep`, where `<level>`
is `sweep.level_key` (`transmission_amp` or `n_photon`).

- `grid` mode: Cartesian product over the two axes. Each entry carries
  `(n_g, <level>, ng_idx, amp_idx)` (1-based indices into the original
  axes; `amp_idx` indexes the level axis) so callers can index
  multidimensional output arrays without extra bookkeeping.
- `list` mode: one entry per `[[sweep.list]]` row, with `(n_g, <level>,
  point_idx)` (1-based).

The result is a flat vector — the orchestrator can iterate it directly,
group by `n_g` for Stage A reuse, etc.
"""
function expand_sweep(sweep)
    lk = sweep.level_key
    if sweep.mode == "grid"
        ng_axis    = _materialize_axis(sweep.grid.n_g)
        level_axis = _materialize_axis(getproperty(sweep.grid, lk))
        out = NamedTuple[]
        for (i, ng) in enumerate(ng_axis), (j, level) in enumerate(level_axis)
            push!(out, NamedTuple{(:n_g, lk, :ng_idx, :amp_idx)}((ng, level, i, j)))
        end
        return out
    elseif sweep.mode == "list"
        return [NamedTuple{(:n_g, lk, :point_idx)}((p.n_g, getproperty(p, lk), i))
                for (i, p) in enumerate(sweep.list)]
    else
        error("unknown sweep.mode \"$(sweep.mode)\"")
    end
end

function _materialize_axis(ax)
    if ax.kind == :range
        return collect(range(ax.min, ax.max; length = ax.length))
    elseif ax.kind == :values
        return ax.values
    else
        error("unknown axis kind $(ax.kind)")
    end
end

"""
    expand_repeat_windows(rep, omega; at = "t_off") → (; windows, snapshots)

Lower a compact "N identical operations" spec into the ordinary
`[[frequency.step]]` window representation used by `tuned_transfer`, plus the
matching per-operation snapshot records. `rep` is the structured repeat spec
`(; qubit::Symbol, count::Int, t_start, width, period)` (as stored in
`cfg.frequency.repeat`); `omega` is the single tune-to frequency applied to every
operation (angular rad/ns). Operation `k` (1-based) occupies
`[t_start + (k-1)*period, t_start + (k-1)*period + width)`.

Returns:
- `windows`   : `Vector` of `(; qubit, t_on, t_off, omega)` step windows
- `snapshots` : `Vector` of `(; op, qubit, t_on, t_off, omega, snapshot_t)` where
                `snapshot_t` is `t_off` (default, `at = "t_off"` — end of the tune
                window) or `t_on + period` (`at = "period_end"` — end of the park).

Pure (no physics deps); called by `load_tuned_dynamics_config` with the
representative `omega`, and re-called per point by the study's `omega` sweep.
"""
function expand_repeat_windows(rep, omega::Real; at::AbstractString = "t_off")
    at in ("t_off", "period_end") ||
        error("expand_repeat_windows: `at` must be \"t_off\" or \"period_end\"; got \"$at\"")
    windows   = NamedTuple[]
    snapshots = NamedTuple[]
    for k in 1:rep.count
        ton    = rep.t_start + (k - 1) * rep.period
        toff   = ton + rep.width
        snap_t = at == "period_end" ? (ton + rep.period) : toff
        push!(windows,   (; qubit = rep.qubit, t_on = ton, t_off = toff, omega = Float64(omega)))
        push!(snapshots, (; op = k, qubit = rep.qubit, t_on = ton, t_off = toff,
                            omega = Float64(omega), snapshot_t = snap_t))
    end
    return (; windows, snapshots)
end

# ═══════════════════════════════════════════════════════════════════════
# Pretty-printing & directory listing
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

"""
    load_parametric_config(device_path, task_path) → NamedTuple

Load a parametric-drive task. Returns:
- `metadata`   : `[metadata]` block or `nothing`
- `qubit`      : transmon component (with `[simParams.qubit]` overlay)
- `resonator`  : resonator component (with `[simParams.resonator]` overlay)
- `coupling`   : transmon–resonator coupling interaction
- `flux`       : `(Ej_max, DC_flux, A_flux, omega_flux, phi_flux, d)` or `nothing`.
                 Required for `"array"` mode. `Ej_max` is taken from the device
                 qubit `physicsParams.Ej`. `d` defaults to 0 (ideal SQUID).
- `modulation` : `(wq_avg, A_m, omega_m)` or `nothing` — direct frequency-domain
                 modulation parameters (rad/ns). Used by `"full"` and `"effective"`
                 modes when `[modulation]` is present; otherwise derived from
                 `[flux]` via `generate_wq_t` + `analyze_modulation_spectrum`.
- `decay`      : `(kappa_r, gamma_q)` — optional decay rates; both default to 0.
- `time`       : `(t_end, dt)` — simulation time grid parameters.
- `sim_mode`   : one of `"full"` | `"array"` | `"effective"`
- `sweep`      : `(param, start, stop, num_points)` or `nothing`. `param` may be
                 `"omega_flux"` (sweeps `[flux]`, all modes), `"omega_m"` or
                 `"A_m"` (sweeps `[modulation]`, `"full"` mode only).

## Parameter source by mode

| Mode          | Required section | Derived params                        |
|---------------|-----------------|---------------------------------------|
| `"array"`     | `[flux]`        | `wq_t` array via `generate_wq_t`      |
| `"full"`      | `[modulation]` OR `[flux]` | if `[modulation]` absent, derives `wq_avg`, `A_m`, `omega_m` via FFT |
| `"effective"` | `[modulation]` OR `[flux]` | same as `"full"`                  |

## Device TOML requirements
The device must have a `[components.qubit1]` transmon entry with `Ec`, `Ej`
(maximum Josephson energy at zero flux), and `ng`. A resonator, coupling
interaction, and an optional waveguide entry follow the standard device format.

## Task TOML format
```toml
[metadata]
experiment_name = "parametric_drive"

[target]
qubit_name     = "qubit1"
resonator_name = "res1"
coupling_name  = "q1_r1_coupling"

[simParams.qubit1]
n_charge_cut = 20
n_energy_cut = 6

[simParams.res1]
dim = 10

# --- Option A: flux domain (required for "array"; optional fallback for others) ---
[flux]
DC_flux    = 0.3    # DC flux bias (Phi/Phi_0)
A_flux     = 0.05   # AC flux amplitude (Phi/Phi_0)
omega_flux = 1.0    # Modulation angular frequency (rad/ns)
phi_flux   = 0.0    # Initial phase (rad)
d          = 0.0    # SQUID junction asymmetry

# --- Option B: frequency domain (for "full"/"effective"; skips flux conversion) ---
# [modulation]
# wq_avg  = 3.14   # Average qubit angular frequency (rad/ns)
# A_m     = 0.10   # Modulation amplitude (rad/ns)
# omega_m = 1.00   # Modulation angular frequency (rad/ns)

[decay]
kappa_r = 0.001   # Resonator decay rate (rad/ns)
gamma_q = 0.0001  # Qubit decay rate (rad/ns)

[time]
t_end = 1000.0    # Total simulation time (ns)
dt    = 0.1       # Time step (ns)

[simulation]
mode = "array"    # "array" | "full" | "effective"

# [sweep]
# param      = "omega_flux"   # "omega_flux" | "omega_m" | "A_m"
# start      = 0.9
# stop       = 1.1
# num_points = 20
```
"""
function load_parametric_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    target_sec = task["target"]
    qname = target_sec["qubit_name"]
    rname = target_sec["resonator_name"]
    qubit     = _attach_sim_params(dev.components[Symbol(qname)], task, qname)
    resonator = _attach_sim_params(dev.components[Symbol(rname)], task, rname)
    coupling  = dev.interactions[Symbol(target_sec["coupling_name"])]

    # Flux drive parameters — optional for "full"/"effective" modes
    flux = if haskey(task, "flux")
        fx = task["flux"]
        (
            Ej_max     = Float64(qubit.physicsParams.Ej),
            DC_flux    = Float64(fx["DC_flux"]),
            A_flux     = Float64(fx["A_flux"]),
            omega_flux = Float64(fx["omega_flux"]),
            phi_flux   = Float64(get(fx, "phi_flux", 0.0)),
            d          = Float64(get(fx, "d", 0.0)),
        )
    else
        nothing
    end

    # Direct frequency-domain modulation — optional; used by "full"/"effective"
    # when present, bypassing flux-to-frequency conversion
    modulation = if haskey(task, "modulation")
        md = task["modulation"]
        (
            wq_avg  = Float64(md["wq_avg"]),
            A_m     = Float64(md["A_m"]),
            omega_m = Float64(md["omega_m"]),
        )
    else
        nothing
    end

    # Validate: "array" mode always needs [flux]; every mode needs at least one source
    sim_mode_raw = haskey(task, "simulation") ? task["simulation"]["mode"] : "array"
    if isnothing(flux) && isnothing(modulation)
        error("Task config must have at least one of [flux] or [modulation].")
    end
    if sim_mode_raw == "array" && isnothing(flux)
        error("Simulation mode \"array\" requires a [flux] section.")
    end

    # Decay rates (optional block)
    if haskey(task, "decay")
        dc = task["decay"]
        decay = (kappa_r = Float64(get(dc, "kappa_r", 0.0)),
                 gamma_q = Float64(get(dc, "gamma_q", 0.0)))
    else
        decay = (kappa_r = 0.0, gamma_q = 0.0)
    end

    # Time grid
    tm = task["time"]
    time = (t_end = Float64(tm["t_end"]), dt = Float64(tm["dt"]))

    # Simulation mode (validated above)
    sim_mode = sim_mode_raw

    # Dressed initial state option (optional, defaults to false)
    use_dressed_initial_state = haskey(task, "simulation") ?
        Bool(get(task["simulation"], "use_dressed_initial_state", false)) : false

    # Dressed e_ops option (optional, defaults to false)
    use_dressed_e_ops = haskey(task, "simulation") ?
        Bool(get(task["simulation"], "use_dressed_e_ops", false)) : false

    # Sweep (optional) — if present, defines a 1-D parameter sweep
    sweep = if haskey(task, "sweep")
        sw = task["sweep"]
        (
            param      = sw["param"],
            start      = Float64(sw["start"]),
            stop       = Float64(sw["stop"]),
            num_points = Int(sw["num_points"]),
        )
    else
        nothing
    end

    # Output (optional)
    output = haskey(task, "output") ? _dict_to_namedtuple(task["output"]) : nothing

    return (; metadata, qubit, resonator, coupling, flux, modulation, decay, time, sim_mode, use_dressed_initial_state, use_dressed_e_ops, sweep, output)
end

"""
    load_parametric_2q1c_config(device_path, task_path) → NamedTuple

Load a parametric 2-qubit + 1-coupler (2Q1C) transfer task: two data qubits and
one tunable coupler, all Duffing oscillators, with exchange couplings q1-c,
q2-c, q1-q2 and a parametrically modulated coupler frequency. Returns:

- `metadata` : `[metadata]` block or `nothing`
- `q1`, `q2`, `c` : elements, each `(; name, omega, alpha, gamma, dim, comp)`
  (GHz; `gamma` defaults to 0.0; `dim` from `[simParams.<name>].dim`, default 3)
- `g_q1c`, `g_q2c`, `g_q1q2` : coupling prefactors `g_const` (the study builds
  `g(t) = g_const * sqrt(omega_a * omega_b(t))` in GHz)
- `modulation` : mode `"ideal"` → `(; mode, A_m, omega_m, phi)`;
  mode `"flux"`  → `(; mode, DC_flux, A_flux, omega_flux, phi_flux, d, Ec, Ej)`
  (`Ec`/`Ej` copied from the coupler's physicsParams)
- `time`    : `(t_end, dt)` in ns
- `initial` : `(; levels)` — per-element Fock levels in tensor order (q1, q2, c)
- `sweep`   : `(; param, start, stop, num_points)` or `nothing`;
  `param` in `"omega_m"` | `"A_m"` (ideal mode) | `"omega_flux"` (flux mode)
- `dims`    : `(q1, q2, c)` truncations

Task TOML format:
```toml
[target]
qubit1_name   = "q1"
qubit2_name   = "q2"
coupler_name  = "coupler"
coupling_q1c  = "q1_c"
coupling_q2c  = "q2_c"
coupling_q1q2 = "q1_q2"

[simParams.q1]
dim = 3

[modulation]                 # mode "ideal" (default)
mode    = "ideal"
A_m     = 0.08               # GHz
omega_m = 0.0976             # GHz
phi     = 0.0                # rad
# mode "flux" instead needs: DC_flux, A_flux, omega_flux (GHz), phi_flux, d,
# and the coupler component must carry physicsParams.Ec + .Ej.

[initial]
levels = [1, 0, 0]           # (q1, q2, coupler)

[time]
t_end = 400.0                # ns
dt    = 0.4                  # ns

[sweep]                      # optional; absent -> single run
param      = "omega_m"       # "omega_m" | "A_m" | "omega_flux"
start      = 0.090
stop       = 0.106
num_points = 17
```

Device TOML requirements: three components of `type = "DuffingOscillator"`
with `physicsParams.omega` + `.alpha` (GHz; `gamma` optional, default 0), the
coupler additionally `Ec` + `Ej` when `mode = "flux"`; three interactions of
`type = "exchange_coupling"` carrying `physicsParams.g_const` (NOT `g` — this
study never constructs `ExchangeCouplingPhyParams`).

Units: the TOML stores plain GHz / ns; the study workflow applies the single
factor of 2pi when assembling H(t) and c_ops (CONVENTIONS.md rule 3).
"""
function load_parametric_2q1c_config(device_path::String, task_path::String)
    dev  = load_device_config(device_path)
    task = TOML.parsefile(task_path)

    metadata = haskey(task, "metadata") ? _dict_to_namedtuple(task["metadata"]) : nothing

    haskey(task, "target") ||
        error("load_parametric_2q1c_config: task config missing [target] section")
    tgt = task["target"]
    for key in ("qubit1_name", "qubit2_name", "coupler_name",
                "coupling_q1c", "coupling_q2c", "coupling_q1q2")
        haskey(tgt, key) ||
            error("load_parametric_2q1c_config: [target] missing required key \"$key\"")
    end

    # Components: 3-level Duffing elements (omega, alpha required; gamma optional).
    function _element(role, name)
        comp = _attach_sim_params(_require_component(dev, name), task, name)
        comp.physicsParams === nothing &&
            error("load_parametric_2q1c_config: component \"$name\" ($role) has no [physicsParams]")
        for p in (:omega, :alpha)
            hasproperty(comp.physicsParams, p) ||
                error("load_parametric_2q1c_config: component \"$name\" ($role) requires physicsParams.$p, missing in $device_path")
        end
        gamma = hasproperty(comp.physicsParams, :gamma) ? Float64(comp.physicsParams.gamma) : 0.0
        dim   = comp.simParams === nothing ? 3 : Int(get(comp.simParams, :dim, 3))
        return (; name = Symbol(name), omega = Float64(comp.physicsParams.omega),
                  alpha = Float64(comp.physicsParams.alpha), gamma, dim, comp)
    end
    q1 = _element("qubit1",  String(tgt["qubit1_name"]))
    q2 = _element("qubit2",  String(tgt["qubit2_name"]))
    c  = _element("coupler", String(tgt["coupler_name"]))

    # Couplings: this study reads g_const, never constructs ExchangeCouplingPhyParams.
    function _g_const(key)
        cname = String(tgt[key])
        entry = _require_interaction(dev, cname)
        (entry.physicsParams !== nothing && hasproperty(entry.physicsParams, :g_const)) ||
            error("load_parametric_2q1c_config: coupling \"$cname\" requires physicsParams.g_const " *
                  "(prefactor of g(t) = g_const*sqrt(omega_a*omega_b); this study does not read " *
                  "physicsParams.g), missing in $device_path")
        return Float64(entry.physicsParams.g_const)
    end
    g_q1c  = _g_const("coupling_q1c")
    g_q2c  = _g_const("coupling_q2c")
    g_q1q2 = _g_const("coupling_q1q2")

    # [modulation] (required): mode "ideal" (default) | "flux".
    haskey(task, "modulation") ||
        error("load_parametric_2q1c_config: missing required [modulation] section")
    md   = task["modulation"]
    mode = String(get(md, "mode", "ideal"))
    mode in ("ideal", "flux") ||
        error("load_parametric_2q1c_config: [modulation].mode must be \"ideal\" or \"flux\"; got \"$mode\"")
    modulation = if mode == "ideal"
        for key in ("A_m", "omega_m")
            haskey(md, key) ||
                error("load_parametric_2q1c_config: [modulation] (mode=\"ideal\") missing required key \"$key\"")
        end
        (; mode, A_m = Float64(md["A_m"]), omega_m = Float64(md["omega_m"]),
           phi = Float64(get(md, "phi", 0.0)))
    else
        for key in ("DC_flux", "A_flux", "omega_flux")
            haskey(md, key) ||
                error("load_parametric_2q1c_config: [modulation] (mode=\"flux\") missing required key \"$key\"")
        end
        for p in (:Ec, :Ej)
            hasproperty(c.comp.physicsParams, p) ||
                error("load_parametric_2q1c_config: [modulation] mode=\"flux\" requires coupler \"$(c.name)\" physicsParams.$p, missing in $device_path")
        end
        (; mode, DC_flux = Float64(md["DC_flux"]), A_flux = Float64(md["A_flux"]),
           omega_flux = Float64(md["omega_flux"]), phi_flux = Float64(get(md, "phi_flux", 0.0)),
           d = Float64(get(md, "d", 0.0)),
           Ec = Float64(c.comp.physicsParams.Ec), Ej = Float64(c.comp.physicsParams.Ej))
    end

    # [time] (required).
    haskey(task, "time") || error("load_parametric_2q1c_config: missing [time] section")
    tm = task["time"]
    for key in ("t_end", "dt")
        haskey(tm, key) || error("load_parametric_2q1c_config: [time] missing required key \"$key\"")
    end
    time = (t_end = Float64(tm["t_end"]), dt = Float64(tm["dt"]))

    # [initial] (optional): Fock levels in tensor order (q1, q2, c); default [1, 0, 0].
    levels = haskey(task, "initial") ? Int.(get(task["initial"], "levels", [1, 0, 0])) : [1, 0, 0]
    length(levels) == 3 ||
        error("load_parametric_2q1c_config: [initial].levels must have exactly 3 entries (q1, q2, coupler)")
    for (lv, el) in zip(levels, (q1, q2, c))
        0 <= lv < el.dim ||
            error("load_parametric_2q1c_config: [initial].levels value $lv out of range for \"$(el.name)\" (dim $(el.dim))")
    end
    initial = (; levels)

    # [sweep] (optional): 1-D parametric dialect, cross-validated against the mode.
    sweep = if haskey(task, "sweep")
        sw = task["sweep"]
        for key in ("param", "start", "stop", "num_points")
            haskey(sw, key) || error("load_parametric_2q1c_config: [sweep] missing required key \"$key\"")
        end
        param = String(sw["param"])
        param in ("omega_m", "A_m", "omega_flux") ||
            error("load_parametric_2q1c_config: [sweep].param must be \"omega_m\" | \"A_m\" (ideal mode) | \"omega_flux\" (flux mode); got \"$param\"")
        if param == "omega_flux"
            mode == "flux" ||
                error("load_parametric_2q1c_config: [sweep].param \"omega_flux\" requires [modulation].mode = \"flux\"")
        else
            mode == "ideal" ||
                error("load_parametric_2q1c_config: [sweep].param \"$param\" requires [modulation].mode = \"ideal\"")
        end
        (sw["num_points"] isa Integer && sw["num_points"] >= 1) ||
            error("load_parametric_2q1c_config: [sweep].num_points must be an integer >= 1")
        (; param, start = Float64(sw["start"]), stop = Float64(sw["stop"]),
           num_points = Int(sw["num_points"]))
    else
        nothing
    end

    dims = (q1 = q1.dim, q2 = q2.dim, c = c.dim)
    return (; metadata, q1, q2, c, g_q1c, g_q2c, g_q1q2, modulation, time, initial, sweep, dims)
end

end # module SimulationConfig
