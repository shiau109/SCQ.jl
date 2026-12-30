# What can be run: every directory of studies/ with a study.toml. Its workflow.jl is loaded for
# `read_case`, which reads and checks a task without computing it.

const STUDIES_DIR = joinpath(ROOT, "studies")
const DEVICES_DIR = joinpath(ROOT, "devices")

struct Study
    name::String
    title::String
    question::String
    needs::String
    measured::Vector{String}      # sections of a task that hold values measured on its device
    mod::Module
end

_study_names() = [s for s in readdir(STUDIES_DIR) if isfile(joinpath(STUDIES_DIR, s, "study.toml"))]

const STUDIES = Dict{String,Study}()
include_dependency(STUDIES_DIR)        # its list of folders: a study that is added later must not be missing from a cached build

for s in _study_names()
    include_dependency(joinpath(STUDIES_DIR, s, "study.toml"))
    m = include(joinpath(STUDIES_DIR, s, "workflow.jl"))
    t = SCQ.check_keys(TOML.parsefile(joinpath(STUDIES_DIR, s, "study.toml")), "$s/study.toml";
                       required = ("module", "title", "question", "needs"), optional = ("measured",))
    nameof(m) == Symbol(t["module"]) || error("$s/workflow.jl defines $(nameof(m)), study.toml says $(t["module"])")
    STUDIES[s] = Study(s, t["title"], t["question"], t["needs"], ["anchor"; get(t, "measured", String[])], m)
end

function study(name)
    haskey(STUDIES, name) || throw(ArgumentError("no study $(repr(name)); there are $(join(sort!(collect(keys(STUDIES))), ", "))"))
    return STUDIES[name]
end

# ---------------------------------------------------------------------------
# Tasks: text without the [twin] section, which the page fills in itself
# ---------------------------------------------------------------------------

_lines(text) = split(replace(text, "\r\n" => "\n"), '\n')
_header(line) = (m = match(r"^\s*\[+\s*([^\]]+?)\s*\]+", line); m === nothing ? nothing : m[1])

"""The task text without its `[twin]` section, blank lines closed up."""
function without_twin(text)
    keep, inside = String[], false
    for l in _lines(text)
        h = _header(l)
        h === nothing || (inside = h == "twin")
        inside || push!(keep, l)
    end
    return strip(replace(join(keep, "\n"), r"\n{3,}" => "\n\n")) * "\n"
end

"""The comment a task file starts with, on one line."""
function headline(text)
    out = String[]
    for l in _lines(text)
        startswith(l, "#") || break
        push!(out, strip(lstrip(l, '#')))
    end
    return join(out, " ")
end

"""The bundled starting points of a study: `(name, file)`, examples first."""
function examples(name)
    dir = joinpath(STUDIES_DIR, study(name).name)
    out = [(d, joinpath(dir, d, "task.toml")) for d in readdir(dir) if isfile(joinpath(dir, d, "task.toml"))]
    t = joinpath(dir, "templates")
    isdir(t) && append!(out, [("templates/" * splitext(f)[1], joinpath(t, f)) for f in readdir(t) if endswith(f, ".toml")])
    return out
end

"""The task text and the design text of a bundled starting point."""
function example(name, which)
    i = findfirst(e -> e[1] == which, examples(name))
    i === nothing && throw(ArgumentError("study $name has no example $(repr(which))"))
    text = read(examples(name)[i][2], String)
    dev = basename(TOML.parse(text)["twin"]["path"])              # every example runs on a device of this repository
    return (task = without_twin(text), device = read(joinpath(DEVICES_DIR, dev, "design.toml"), String), from = "devices/" * dev)
end

# ---------------------------------------------------------------------------
# Devices as text and as a summary
# ---------------------------------------------------------------------------

_num(x) = string(Float64(x))

function _param_text(p::Param, default::Symbol)
    b = p.belief
    v = b isa Fixed ? _num(b.value) : b isa Gaussian ? "{ value = $(_num(b.mean)), sigma = $(_num(b.sigma)) }" :
        "{ range = [$(_num(b.lo)), $(_num(b.hi))] }"
    p.scope == default && return v
    return b isa Fixed ? "{ value = $v, scope = \"$(p.scope)\" }" : replace(v, r" }$" => ", scope = \"$(p.scope)\" }")
end

"""A device as the text of a `design.toml`, with the source of each value as a comment."""
function device_text(d::Device; title = "")
    io = IOBuffer()
    isempty(title) || println(io, "# ", title, "\n")
    println(io, "[chip]\nname = ", repr(d.chip))
    function rows(params, schema)
        for k in sort!(collect(keys(params)))
            p = params[k]
            src = replace(p.source, r"[\r\n]+" => " ")
            println(io, k, " = ", _param_text(p, schema[k].scope), isempty(src) ? "" : "   # " * src)
        end
    end
    for n in element_names(d)
        e = d.elements[n]
        println(io, "\n[elements.$n]\ntype = ", repr(e.type))
        rows(e.params, SCQ.Devices.ELEMENT_SCHEMA[e.type])
    end
    for n in coupling_names(d)
        c = d.couplings[n]
        println(io, "\n[couplings.$n]\ntype = ", repr(c.type), "\nbetween = [\"$(c.between[1])\", \"$(c.between[2])\"]")
        rows(c.params, SCQ.Devices.COUPLING_SCHEMA[c.type])
    end
    for n in control_names(d)
        l = d.controls[n]
        if l isa SCQ.Devices.FluxLine
            println(io, "\n[controls.$n]\ntype = \"flux_line\"\n\n[controls.$n.M]")
            rows(l.M, Dict(k => SCQ.Devices.CONTROL_TYPES["flux_line"] for k in keys(l.M)))
        else
            println(io, "\n[controls.$n]\ntype = \"drive_line\"\ntarget = \"$(l.target)\"")
            l.rabi_per_amp === nothing || rows(Dict(:rabi_per_amp => l.rabi_per_amp), Dict(:rabi_per_amp => SCQ.Devices.CONTROL_TYPES["drive_line"]))
        end
    end
    return String(take!(io))
end

"""
What an element is at the operating point: bare f01 and anharmonicity, or a resonator's f (GHz).
With ng unknown, the middle of its values at ng = 0 and 0.5 and half their difference.
"""
function _element_summary(d::Device, op::OpPoint, e::Symbol)
    t = element(d, e).type
    out = Dict{String,Any}("name" => string(e), "type" => t)
    try
        if t == "resonator"
            out["f"] = nominal(d, e, :f)
            return out
        end
        levels(o) = (E = local_model(d, e, resolve(d, o), Charge(15, 3)).E; [E[2], E[3] - 2E[2]])
        if physical_ng_known(d, op, e)
            out["f01"], out["alpha"] = levels(op)
        else
            a, b = levels(at_point(op, e; ng = 0.0)), levels(at_point(op, e; ng = 0.5))
            out["f01"], out["alpha"] = (a .+ b) ./ 2
            out["f01_spread"] = abs(a[1] - b[1]) / 2
        end
    catch err
        out["unknown"] = message(err)
    end
    return out
end

function physical_ng_known(d, op, e)
    s = get(op.settings, e, nothing)
    s isa AbstractDict && haskey(s, :ng) && return true
    p = get(element(d, e).params, :ng, nothing)
    return p !== nothing && hasnominal(p)
end

"""The element a control line belongs to: the one it moves most, or drives."""
_main(l) = l isa SCQ.Devices.FluxLine ? argmax(e -> abs(hasnominal(l.M[e]) ? nominal(l.M[e]) : 0.0), sort!(collect(keys(l.M)))) : l.target

"""The names of a device and what its elements are at `op`."""
function summary(d::Device, op::OpPoint = OpPoint())
    reach(l) = l isa SCQ.Devices.FluxLine ? sort!(string.(collect(keys(l.M)))) : [string(l.target)]
    return Dict{String,Any}(
        "chip" => d.chip,
        "elements" => [_element_summary(d, op, e) for e in element_names(d)],
        "couplings" => [Dict("name" => string(n), "between" => string.(collect(d.couplings[n].between))) for n in coupling_names(d)],
        "controls" => [Dict("name" => string(n), "reach" => reach(d.controls[n]), "element" => string(_main(d.controls[n])),
                            "type" => d.controls[n] isa SCQ.Devices.FluxLine ? "flux_line" : "drive_line") for n in control_names(d)])
end

# ---------------------------------------------------------------------------
# Errors as one line
# ---------------------------------------------------------------------------

"""The message of an error as the person who wrote the task needs it, without the Julia type."""
function message(err)
    while true
        if err isa CompositeException && !isempty(err.exceptions)
            err = first(err.exceptions)
        elseif err isa TaskFailedException
            err = err.task.exception
        elseif err isa LoadError
            err = err.error
        elseif err isa CapturedException
            err = err.ex
        else
            break
        end
    end
    err isa ArgumentError && return err.msg
    return sprint(showerror, err; context = :color => false)
end
