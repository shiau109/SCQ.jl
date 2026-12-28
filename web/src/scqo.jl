# The latest measured values of a chip, read from the viewer of SCQO, as changes to a task.
#
# SCQO keeps one value per quantity and does not say where the chip was parked when it was measured.
# A run does. So a value is used only when a run set it and every flux line stood where it stands
# now; of several, the newest. Nothing is sent to SCQO, and nothing is converted except the unit.

const SCQO_SCHEMA = 1
const SAME_BIAS = 1e-4            # V: closer than this is the same standing bias

"""One JSON answer of a viewer; an ArgumentError in plain words when there is none."""
function _ask(source, base, path)
    url = rstrip(base, '/') * path
    r = try
        HTTP.get(url; connect_timeout = 5, readtimeout = 20, retry = false, redirect = false, status_exception = false)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$source ($base) does not answer"))
    end
    if r.status == 404
        why = try
            String(JSON.parse(String(r.body))["detail"])
        catch
            ""
        end
        # "Not Found" is the web framework's own answer: the viewer does not know the address at all
        why in ("", "Not Found") && (why = "its SCQO is older than this page needs (7.6.0)")
        throw(ArgumentError("$source: $why"))
    end
    r.status == 200 || throw(ArgumentError("$source answered $(r.status)"))
    x = try
        JSON.parse(String(r.body); dicttype = Dict{String,Any})
    catch
        throw(ArgumentError("$source did not answer with data; is $base the viewer of SCQO?"))
    end
    x isa AbstractDict && get(x, "schema", nothing) == SCQO_SCHEMA ||
        throw(ArgumentError("$source gives its values in form $(x isa AbstractDict ? get(x, "schema", "?") : "?"); this page reads form $SCQO_SCHEMA"))
    return x
end

_seg(x) = HTTP.escapeuri(String(x))

"""The setups of a sample at every source, the one to take first: in the active cooldown, last run newest."""
function scqo_setups(sources, sample)
    out, errors = Dict{String,Any}[], String[]
    for (name, base) in sort!(collect(sources))
        try
            for s in _ask(name, base, "/device/$(_seg(sample))/setups.json")["setups"]
                push!(out, merge(Dict{String,Any}(s), Dict{String,Any}("source" => name)))
            end
        catch err
            err isa ArgumentError || rethrow()
            push!(errors, err.msg)
        end
    end
    sort!(out; by = s -> (s["active"], something(get(s, "latest_run_at", nothing), "")), rev = true)
    return Dict("sample" => sample, "setups" => out, "errors" => errors)
end

function scqo_values(sources, source, sample, cooldown, setup)
    haskey(sources, source) || throw(ArgumentError("no SCQO named $(repr(source)) in the configuration"))
    x = _ask(source, sources[source], "/setup/$(_seg(sample))/$(_seg(cooldown))/$(_seg(setup))/values.json")
    x["device"] == sample || throw(ArgumentError("$source answered with $(x["device"]) instead of $sample"))
    return x
end

# ---------------------------------------------------------------------------
# From stored values to settings
# ---------------------------------------------------------------------------

"""The standing bias (V) of a twin's flux line among biases named as SCQO names them, or `nothing`."""
function _bias(names::ScqoNames, line::Symbol, biases)
    biases === nothing && return nothing
    for a in names.flux_lines[line]
        v = get(biases, a, nothing)
        v isa AbstractDict && (v = get(v, "value", nothing))
        v isa Real && return Float64(v)
    end
    return nothing
end

"""The flux lines whose bias in a run is not the present one, and those of which one of the two is unknown."""
function _moved(names::ScqoNames, then, now)
    out = Dict{Symbol,String}()
    for l in keys(names.flux_lines)
        a, b = _bias(names, l, then), _bias(names, l, now)
        if a === nothing || b === nothing
            out[l] = "the bias of $l is not known"
        elseif abs(a - b) > SAME_BIAS
            out[l] = "$l stood at $(round(a; digits = 5)) V, now $(round(b; digits = 5)) V"
        end
    end
    return out
end

"""The flux lines that move `e` most, i.e. its own."""
_own_lines(d::Device, e::Symbol) = [n for n in control_names(d) if d.controls[n] isa SCQ.Devices.FluxLine && _main(d.controls[n]) == e]

"""
The newest of `candidates` (entries of `values`) that a run measured where the chip stands now.
Returns `(entry, usable, note, passed_over)`: when none applies, the newest one with the reason. One that
only another element's line has left behind can be used on purpose; `usable` is then `"ask"`.
"""
function _pick(candidates, names, now, own)
    judged = map(sort(candidates; by = v -> something(get(v["source"], "timestamp", nothing), ""), rev = true)) do v
        s = v["source"]
        s["status"] == "run" || return (v, "no", s["status"] == "manual" ? "set by hand, not by a run" : "not set by a run")
        get(s, "idle_flux", nothing) === nothing && return (v, "no", "the biases of its run are not known")
        moved = _moved(names, s["idle_flux"], now)
        isempty(moved) && return (v, "yes", "")
        why = join((moved[k] for k in sort!(collect(keys(moved)))), "; ")
        return (v, any(in(own), keys(moved)) ? "no" : "ask", why)
    end
    isempty(judged) && return nothing
    i = something(findfirst(j -> j[2] == "yes", judged), findfirst(j -> j[2] == "ask", judged), 1)
    others = [Dict("field" => v["field"], "value" => v["value"], "note" => note) for (k, (v, _, note)) in enumerate(judged) if k != i && !isempty(note)]
    return judged[i]..., others
end

"""The elements whose flux the task sets itself; a standing bias on their line would contradict it."""
function _set_by_task(task)
    out = Set{Symbol}(Symbol.(keys(get(task, "idle", Dict()))))
    for (k, v) in get(task, "at", Dict())
        v isa AbstractDict && haskey(v, "flux") && push!(out, Symbol(k))
    end
    sw = get(task, "sweep", nothing)
    sw isa AbstractDict && get(sw, "tune", nothing) isa AbstractString && push!(out, Symbol(sw["tune"]))
    return out
end

"""
    measured_settings(values, names, device, task, study) -> rows

What the stored values say about the settings of `task`: the standing bias of every line that reaches a
modelled element (`[at]`, V), the f01 of every modelled transmon (`[anchor]`, GHz) and, for a study with a
`[field]`, the readout resonator. One row is `section`, `key`, `now` (in the task), `new`, `unit`, `use`
(`"yes"`, `"ask"`, `"no"`), `note` and where the value came from.
"""
function measured_settings(x, names::ScqoNames, d::Device, task, study::AbstractString)
    rows, now = Dict{String,Any}[], x["idle_flux"]
    model = [Symbol(k) for k in keys(get(task, "model", Dict())) if haskey(d.elements, Symbol(k))]
    fixed = _set_by_task(task)
    current(section, key) = (t = get(task, section, nothing); v = t isa AbstractDict ? get(t, key, nothing) : nothing;
                             v isa AbstractDict ? get(v, "f01", nothing) : v)
    row(section, key, new, unit, use, note; kw...) = push!(rows, merge(Dict{String,Any}("section" => section, "key" => String(key),
        "now" => current(section, String(key)), "new" => new, "unit" => unit, "use" => use, "note" => note), Dict{String,Any}(string(k) => v for (k, v) in kw)))

    for l in control_names(d)
        c = d.controls[l]
        c isa SCQ.Devices.FluxLine || continue
        reached = [e for e in keys(c.M) if e in model]
        isempty(reached) && current("at", String(l)) === nothing && continue
        clash = [e for e in reached if e in fixed]
        v = _bias(names, l, now)
        entry = something((get(now, a, nothing) for a in names.flux_lines[l] if get(now, a, nothing) !== nothing)..., Some(Dict{String,Any}()))
        if !isempty(clash)
            row("at", l, v, "V", "no", "the settings already say where $(join(clash, ", ")) is tuned to")
        elseif v === nothing
            row("at", l, nothing, "V", "no", "SCQO does not know the bias of this line")
        else
            row("at", l, round(v; digits = 7), "V", "yes", get(entry, "from", "") == "run" ? "not stored; as it was in the last run" : ""; run = get(entry, "run_id", nothing))
        end
    end

    function measured(section, key, candidates, own; scale = 1e-9, unit = "GHz")            # 100 Hz in a frequency, 1 Hz in [field]
        p = _pick(candidates, names, now, own)
        p === nothing && return
        v, use, note, others = p
        s = v["source"]
        row(section, key, round(v["value"] * scale; digits = section == "field" ? 9 : 7), unit, use, note; run = get(s, "run_id", nothing), time = get(s, "timestamp", nothing),
            experiment = get(s, "experiment", nothing), field = v["field"], others)
    end
    of(name) = [k for (k, e) in name]
    for e in sort(model)
        element(d, e).type == "resonator" && continue
        targets = of(filter(p -> p[2] == e, names.elements))
        isempty(targets) && continue
        t = only(targets)
        if e in fixed
            row("anchor", e, nothing, "GHz", "no", "the settings already say where $e is tuned to")
            continue
        end
        # what the drive line plays is the f01 as well, when a run has set it; it is the one that follows a moved bias
        measured("anchor", e, [v for v in x["values"] if (v["entity"] == t && v["field"] == "f_01_hz") ||
                                                          (endswith(v["entity"], "." * t) && v["field"] == "drive_freq_hz")], _own_lines(d, e))
    end
    if "field" in SCQWeb.study(study).measured && get(task, "mist", nothing) isa AbstractDict
        r, q = Symbol(get(task["mist"], "resonator", "")), Symbol(get(task["mist"], "qubit", ""))
        for t in of(filter(p -> p[2] == r, names.resonators)), (key, field) in (("f_r", "f_dress0_hz"), ("chi", "chi_hz"), ("kappa", "kappa_tot_hz"))
            measured("field", key, [v for v in x["values"] if v["entity"] == t * "_res" && v["field"] == field],
                     haskey(d.elements, q) ? _own_lines(d, q) : Symbol[])
        end
    end
    return rows
end

"""The names a chip has in SCQO, from the twin or the simulation that a request takes its device from."""
function request_names(from, twins, data)
    if haskey(from, "twin")
        from["twin"] in twins || throw(ArgumentError("$(from["twin"]) is not one of the twins of this server"))
        return read_names(open_twin(from["twin"]))
    elseif haskey(from, "simulation")
        dir = names_directory(data, from["simulation"], twins)
        dir === nothing || return read_names(open_twin(dir))
        throw(ArgumentError("this simulation does not say what its chip is called in SCQO; choose its twin as the device"))
    end
    throw(ArgumentError("only a chip with a twin has names in SCQO"))
end

"""Where the `scqo.toml` of a simulation is: in its own copy, else in the twin it was made from."""
function names_directory(data, id, twins)
    dir = joinpath(simulation_dir(data, id), DEVICE)
    isfile(joinpath(dir, "scqo.toml")) && return dir
    from = get(read_record(simulation_dir(data, id))["device"], "from", "")
    return from in twins && isfile(joinpath(from, "scqo.toml")) ? from : nothing
end
