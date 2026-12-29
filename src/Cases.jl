"""
    Cases

A study runs on a CASE: a directory with a `task.toml`, into which the results
are written (`output/`). The task names the twin, the version, the model and
the operating point, and then says what the study should do:

```toml
[twin]
path    = "../../../devices/paper_q1"   # a twin directory, relative to the case
version = "design"                      # optional; default: the twin's HEAD

[model]                                 # element = representation
q1 = "Charge(15, 5)"

[at]                                    # optional; the operating point
q1 = { ng = 0.25 }

[anchor]                                # optional; f01 measured at [at], GHz
q1 = 4.91

[sweep]                                 # the rest belongs to the study
...
```

Every key is checked: a key the study does not know is an error, so a typing
mistake cannot silently fall back to a default.
"""
module Cases

using TOML
using ..Twins
using ..Devices
using ..Controls
using ..Models
using ..Dynamics: anchor
using ..Store

export Case, open_case, case_provenance, axis, output_dir, results_path, section, table_array, check_keys,
       at_point, task_element, anchored

"""
An opened case: where it is, the parsed task, the twin it uses and the query it defines.
`device` is the version moved onto the measured frequencies of `[anchor]` (`f01`, `by`);
`moved` lists what that changed (see `anchor`), and is empty without an `[anchor]`.
"""
struct Case
    dir::String
    task::Dict{String,Any}
    twin::Twin
    version::String
    device::Device
    spec::ModelSpec
    op::OpPoint
    f01::Dict{Symbol,Float64}
    by::Dict{Symbol,Symbol}
    moved::Vector{Any}
end

"""Throw unless `t` has all of `required` and nothing outside `required` and `optional`."""
function check_keys(t::AbstractDict, where::AbstractString; required = (), optional = ())
    lost = [k for k in required if !haskey(t, k)]
    bad = sort!([k for k in keys(t) if !(k in required) && !(k in optional)])
    isempty(lost) || throw(ArgumentError("$where: missing $(join(lost, ", "))" *
                                         (isempty(bad) ? "" : "; unknown key(s) $(join(bad, ", "))")))
    isempty(bad) || throw(ArgumentError("$where: unknown key(s) $(join(bad, ", ")); known: " *
                                        join(sort!(String[required..., optional...]), ", ")))
    return t
end

"""
    open_case(dir; sections, together = true) -> Case

`sections`: the study's own top-level names in `task.toml`. `together = false`: the study never models the elements of
`[model]` in one system (a whole chip would be too large), so `[anchor]` moves each in a model of its own.
"""
function open_case(dir::AbstractString; sections = (), together::Bool = true)
    root = abspath(dir)
    path = joinpath(root, "task.toml")
    isfile(path) || throw(ArgumentError("$root is not a case directory: no task.toml"))
    task = TOML.parsefile(path)
    check_keys(task, "task.toml"; required = ("twin", "model"), optional = ("at", "anchor", sections...))
    t = check_keys(task["twin"], "task.toml [twin]"; required = ("path",), optional = ("version",))
    tw = open_twin(isabspath(t["path"]) ? t["path"] : joinpath(root, t["path"]))
    version = String(get(t, "version", head(tw)))
    dev, spec = device(tw; version), parse_spec(task["model"])
    for e in sort!(collect(keys(spec.reps)))
        haskey(dev.elements, e) || throw(ArgumentError(
            "task.toml [model]: the device has no element $e; it has $(join(element_names(dev), ", "))"))
    end
    f01, by = _read_anchor(task, spec)
    c = Case(root, task, tw, version, dev, spec, OpPoint(get(task, "at", Dict{String,Any}())), f01, by, [])
    here, moved = anchored(c, dev; together)
    return Case(root, task, tw, version, here, spec, c.op, f01, by, moved)
end

"""`[anchor]`: `q1 = 4.91` or `q1 = { f01 = 4.91, by = "flux_offset" }`, for elements of the model."""
function _read_anchor(task, spec)
    f01, by = Dict{Symbol,Float64}(), Dict{Symbol,Symbol}()
    for (e, v) in check_keys(get(task, "anchor", Dict{String,Any}()), "task.toml [anchor]"; optional = string.(keys(spec.reps)))
        if v isa AbstractDict
            check_keys(v, "task.toml [anchor] $e"; required = ("f01",), optional = ("by",))
            by[Symbol(e)] = Symbol(get(v, "by", "Ej"))
        end
        x = v isa AbstractDict ? v["f01"] : v
        x isa Real && !(x isa Bool) || throw(ArgumentError("task.toml [anchor] $e: expected a frequency in GHz, got $(repr(x))"))
        f01[Symbol(e)] = x
    end
    return f01, by
end

"""`anchored(case, device; together) -> (device, changes)`: any device moved onto the `[anchor]` of the case."""
function anchored(c::Case, dev::Device; together::Bool = true)
    isempty(c.f01) && return dev, []
    together && return anchor(dev, c.op, c.spec, c.f01; c.by)
    changes = []
    for (e, f) in sort!(collect(c.f01))
        dev, moved = anchor(dev, c.op, ModelSpec(e => c.spec.reps[e]), Dict(e => f); by = filter(x -> first(x) == e, c.by))
        append!(changes, moved)
    end
    return dev, changes
end

"""`task_element(case, name, where)`: the element `name` as a Symbol, which must be in `[model]`."""
function task_element(c::Case, name, where::AbstractString)
    e = Symbol(name)
    haskey(c.spec.reps, e) || throw(ArgumentError("$where: $e is not in [model]"))
    return e
end

case_provenance(c::Case) = provenance(c.twin, c.version, c.spec)

"""`section(case, name; required, optional)`: a checked table of the task (empty when absent and nothing is required)."""
section(c::Case, name::AbstractString; required = (), optional = ()) =
    check_keys(get(c.task, name, Dict{String,Any}()), "task.toml [$name]"; required, optional)

"""`table_array(case, name; ...)`: the checked entries of `[[name]]`."""
function table_array(c::Case, name::AbstractString; required = (), optional = ())
    v = get(c.task, name, Any[])
    v isa AbstractVector || throw(ArgumentError("task.toml: write [[$name]], not [$name]"))
    return [check_keys(t, "task.toml [[$name]] $i"; required, optional) for (i, t) in enumerate(v)]
end

"""A sweep axis: a number, a list, or `{ min, max, length }`."""
function axis(x, where::AbstractString)
    x isa Real && !(x isa Bool) && return [Float64(x)]
    if x isa AbstractVector && !isempty(x) && all(v -> v isa Real, x)
        return Float64.(x)
    elseif x isa AbstractDict
        check_keys(x, where; required = ("min", "max", "length"))
        return collect(range(Float64(x["min"]), Float64(x["max"]); length = Int(x["length"])))
    end
    throw(ArgumentError("$where: expected a number, a list of numbers or { min, max, length }"))
end

"""The operating point with an element's overrides changed, e.g. `at_point(op, :q1; ng = 0.3)`."""
function at_point(op::OpPoint, e::Symbol; kw...)
    old = get(op.settings, e, Dict{Symbol,Float64}())
    return OpPoint(merge(op.settings, Dict{Symbol,Any}(e => merge(Dict{Symbol,Float64}(old),
                                                                  Dict{Symbol,Float64}(kw...)))))
end

output_dir(c::Case) = joinpath(c.dir, "output")
results_path(c::Case) = joinpath(c.dir, "output", "results.h5")

end # module Cases
