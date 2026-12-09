"""
    Devices

What the chip is: physical elements (nodes), couplings (edges) and control
lines (instrument -> physics maps), each parameter a `Param`. A device holds
no truncation, no representation and no operating point. See
docs/design/digital_twin.md, sec. 3.2 and 6.

A parameter that is absent is UNKNOWN, not zero. Parsing accepts an incomplete
device (a design in progress); a computation states what it needs with
`require`, which names everything missing at once. Unknown keys are errors.
"""
module Devices

using SHA
using ..Params

export ParamSpec, ELEMENT_SCHEMA, COUPLING_SCHEMA, CONTROL_TYPES,
       Element, Coupling, ControlLine, FluxLine, DriveLine, Device,
       parse_device, device_to_toml, content_hash,
       element, coupling, control, element_names, coupling_names, control_names,
       hasparam, param, nominal, require, with_params, flux_lines_reaching

# ---------------------------------------------------------------------------
# Schema
# ---------------------------------------------------------------------------

"""Kind, default scope, and whether a model of the component needs it."""
struct ParamSpec
    kind::Symbol
    scope::Symbol
    required::Bool
end

const _P = ParamSpec

"""Parameters each element type may carry (docs/design/digital_twin.md sec. 6)."""
const ELEMENT_SCHEMA = Dict{String,Dict{Symbol,ParamSpec}}(
    "transmon" => Dict(
        :Ec   => _P(:freq, :chip, true),
        :Ej   => _P(:freq, :chip, true),
        :ng   => _P(:none, :cooldown, false),
        :T1   => _P(:time, :cooldown, false),
        :Tphi => _P(:time, :cooldown, false),
    ),
    "tunable_transmon" => Dict(
        :Ec          => _P(:freq, :chip, true),
        :Ej_max      => _P(:freq, :chip, true),
        :d           => _P(:none, :chip, true),
        :flux_offset => _P(:flux, :cooldown, false),
        :ng          => _P(:none, :cooldown, false),
        :T1          => _P(:time, :cooldown, false),
        :Tphi        => _P(:time, :cooldown, false),
    ),
    "resonator" => Dict(
        :f         => _P(:freq, :chip, true),
        :kappa_int => _P(:freq, :cooldown, false),
        :kappa_ext => _P(:freq, :chip, false),
    ),
)

"""Parameters each coupling type may carry. `g` multiplies Q_A * Q_B (sec. 6)."""
const COUPLING_SCHEMA = Dict{String,Dict{Symbol,ParamSpec}}(
    "capacitive" => Dict(:g => _P(:freq, :chip, true)),
)

"""Control line types and the spec of their parameters."""
const CONTROL_TYPES = Dict{String,ParamSpec}(
    "flux_line"  => _P(:flux_per_voltage, :cooldown, true),   # each M entry
    "drive_line" => _P(:freq, :cooldown, false),              # rabi_per_amp
)

"""Element types whose flux is set by flux lines."""
const _TUNABLE = ("tunable_transmon",)

# ---------------------------------------------------------------------------
# Types
# ---------------------------------------------------------------------------

struct Element
    name::Symbol
    type::String
    params::Dict{Symbol,Param}
end

struct Coupling
    name::Symbol
    type::String
    between::Tuple{Symbol,Symbol}
    params::Dict{Symbol,Param}
end

abstract type ControlLine end

"""A flux line: `M[e]` (Phi0/V) for every element `e` it reaches (crosstalk included)."""
struct FluxLine <: ControlLine
    name::Symbol
    M::Dict{Symbol,Param}
end

"""A drive line on one element; `rabi_per_amp` (GHz per unit amplitude) may be unknown."""
struct DriveLine <: ControlLine
    name::Symbol
    target::Symbol
    rabi_per_amp::Union{Param,Nothing}
end

"""
    Device

An immutable snapshot of the chip. Components are looked up by name; every
name (element, coupling, control) is unique across the device, because an
operating point refers to elements and control lines by name.
"""
struct Device
    chip::String
    elements::Dict{Symbol,Element}
    couplings::Dict{Symbol,Coupling}
    controls::Dict{Symbol,ControlLine}
end

element_names(d::Device) = sort!(collect(keys(d.elements)))
coupling_names(d::Device) = sort!(collect(keys(d.couplings)))
control_names(d::Device) = sort!(collect(keys(d.controls)))

function element(d::Device, name::Symbol)
    haskey(d.elements, name) || throw(ArgumentError("no element $name in device; elements: " *
                                               join(element_names(d), ", ")))
    return d.elements[name]
end

function coupling(d::Device, name::Symbol)
    haskey(d.couplings, name) || throw(ArgumentError("no coupling $name in device; couplings: " *
                                                join(coupling_names(d), ", ")))
    return d.couplings[name]
end

function control(d::Device, name::Symbol)
    haskey(d.controls, name) || throw(ArgumentError("no control line $name in device; controls: " *
                                               join(control_names(d), ", ")))
    return d.controls[name]
end

"""The element or coupling called `name` (parameters live on these two)."""
function _component(d::Device, name::Symbol)
    haskey(d.elements, name) && return d.elements[name]
    haskey(d.couplings, name) && return d.couplings[name]
    throw(ArgumentError("no element or coupling $name in device"))
end

_schema(c::Element) = ELEMENT_SCHEMA[c.type]
_schema(c::Coupling) = COUPLING_SCHEMA[c.type]
_section(::Element) = "elements"
_section(::Coupling) = "couplings"

hasparam(d::Device, comp::Symbol, name::Symbol) = haskey(_component(d, comp).params, name)

"""The `Param` `name` of element or coupling `comp`; throws if it is unknown."""
function param(d::Device, comp::Symbol, name::Symbol)
    c = _component(d, comp)
    haskey(_schema(c), name) || throw(ArgumentError(
        "$(c.type) $comp has no parameter $name; it may have: " *
        join(sort!(collect(keys(_schema(c)))), ", ")))
    haskey(c.params, name) || throw(ArgumentError(
        "$(_section(c)).$comp.$name is unknown (not given in the twin)"))
    return c.params[name]
end

"""The nominal value of a parameter; throws for an unknown one or an `Interval`."""
Params.nominal(d::Device, comp::Symbol, name::Symbol) =
    nominal(param(d, comp, name); name = "$(_section(_component(d, comp))).$comp.$name")

"""
    require(d)
    require(d, needs)

Throw one error naming every missing parameter. With no `needs`, checks the
required parameters of every element and coupling. `needs` is a collection
of `comp => [names...]` pairs.
"""
function require(d::Device, needs)
    missing_ = String[]
    for (comp, names) in needs
        c = _component(d, Symbol(comp))
        for n in names
            haskey(_schema(c), Symbol(n)) || throw(ArgumentError(
                "$(c.type) $comp has no parameter $n"))
            haskey(c.params, Symbol(n)) || push!(missing_, "$(_section(c)).$comp.$n")
        end
    end
    isempty(missing_) || throw(ArgumentError(
        "the twin does not know: " * join(sort!(missing_), ", ")))
    return nothing
end

function require(d::Device)
    needs = Pair{Symbol,Vector{Symbol}}[]
    for c in Iterators.flatten((values(d.elements), values(d.couplings)))
        req = [k for (k, s) in _schema(c) if s.required]
        push!(needs, c.name => req)
    end
    return require(d, needs)
end

"""
    with_params(d, updates) -> Device

A new device with some parameters replaced (or added). `updates` maps a key
to a `Param`; the keys are

- `(component, name)` for a parameter of an element or coupling;
- `(drive_line, :rabi_per_amp)`;
- `(flux_line, :M, element)` for one entry of a flux line.

The input device is not modified.
"""
function with_params(d::Device, updates::AbstractDict)
    elements = Dict(k => Element(v.name, v.type, copy(v.params)) for (k, v) in d.elements)
    couplings = Dict(k => Coupling(v.name, v.type, v.between, copy(v.params)) for (k, v) in d.couplings)
    controls = Dict{Symbol,ControlLine}(
        k => (v isa FluxLine ? FluxLine(v.name, copy(v.M)) : v) for (k, v) in d.controls)
    checkkind(p, spec, what) = p.kind == spec.kind || throw(ArgumentError(
        "$what has kind :$(spec.kind), the update has :$(p.kind)"))

    for (key, p) in updates
        key = Symbol.(Tuple(key))
        if length(key) == 3
            line, m, e = key
            l = get(controls, line, nothing)
            (l isa FluxLine && m == :M) || throw(ArgumentError(
                "update key $(key): a 3-part key must be (flux_line, :M, element)"))
            (haskey(elements, e) && elements[e].type in _TUNABLE) ||
                throw(ArgumentError("update key $(key): $e is not a flux-tunable element"))
            checkkind(p, CONTROL_TYPES["flux_line"], "controls.$line.M.$e")
            l.M[e] = p
        elseif length(key) == 2
            comp, name = key
            if haskey(controls, comp)
                l = controls[comp]
                (l isa DriveLine && name == :rabi_per_amp) || throw(ArgumentError(
                    "update key $(key): a control line takes (drive_line, :rabi_per_amp) " *
                    "or (flux_line, :M, element)"))
                checkkind(p, CONTROL_TYPES["drive_line"], "controls.$comp.rabi_per_amp")
                controls[comp] = DriveLine(l.name, l.target, p)
            else
                target = haskey(elements, comp) ? elements[comp] :
                         haskey(couplings, comp) ? couplings[comp] :
                         throw(ArgumentError("no element, coupling or control line $comp in device"))
                spec = get(_schema(target), name, nothing)
                spec === nothing && throw(ArgumentError("$(target.type) $comp has no parameter $name"))
                checkkind(p, spec, "$comp.$name")
                target.params[name] = p
            end
        else
            throw(ArgumentError("update key $(key) must have 2 or 3 parts"))
        end
    end
    return Device(d.chip, elements, couplings, controls)
end

"""The flux lines that reach element `e`, as `(line, M)` pairs."""
function flux_lines_reaching(d::Device, e::Symbol)
    out = Tuple{Symbol,Param}[]
    for name in control_names(d)
        line = d.controls[name]
        line isa FluxLine && haskey(line.M, e) && push!(out, (name, line.M[e]))
    end
    return out
end

# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

const _TOP_KEYS = ("chip", "elements", "couplings", "controls")

_checkkeys(raw, allowed, where) = begin
    bad = setdiff(collect(keys(raw)), allowed)
    isempty(bad) || throw(ArgumentError(
        "$where: unknown key(s) $(join(sort!(bad), ", ")); allowed: $(join(sort!(collect(allowed)), ", "))"))
end

_table(raw, key, where) = begin
    t = get(raw, key, Dict{String,Any}())
    t isa AbstractDict || throw(ArgumentError("$where.$key must be a table"))
    t
end

function _parse_params(raw, schema, skip, where)
    params = Dict{Symbol,Param}()
    for (k, v) in raw
        k in skip && continue
        spec = get(schema, Symbol(k), nothing)
        spec === nothing && throw(ArgumentError(
            "$where: unknown parameter $k; allowed: " *
            join(sort!(String.(collect(keys(schema)))), ", ")))
        params[Symbol(k)] = parse_param(v, spec.kind, spec.scope; where = "$where.$k")
    end
    return params
end

function _type(raw, known, where)
    haskey(raw, "type") || throw(ArgumentError("$where: missing `type`"))
    t = raw["type"]
    (t isa AbstractString && haskey(known, t)) || throw(ArgumentError(
        "$where: unknown type $(repr(t)); known: $(join(sort!(collect(keys(known))), ", "))"))
    return String(t)
end

"""
    parse_device(raw::AbstractDict; where = "device") -> Device

Build a `Device` from a parsed TOML table with the sections `[chip]`,
`[elements.*]`, `[couplings.*]` and `[controls.*]`. Values are converted to
canonical units; unknown keys, unknown types, dangling references and
duplicate names are errors.
"""
function parse_device(raw::AbstractDict; where::AbstractString = "device")
    _checkkeys(raw, _TOP_KEYS, where)

    chip_raw = _table(raw, "chip", where)
    _checkkeys(chip_raw, ("name", "description"), "$where.chip")
    chip = String(get(chip_raw, "name", ""))

    elements = Dict{Symbol,Element}()
    for (name, er) in _table(raw, "elements", where)
        w = "$where: elements.$name"
        er isa AbstractDict || throw(ArgumentError("$w must be a table"))
        t = _type(er, ELEMENT_SCHEMA, w)
        elements[Symbol(name)] = Element(Symbol(name), t,
                                         _parse_params(er, ELEMENT_SCHEMA[t], ("type",), "elements.$name"))
    end

    couplings = Dict{Symbol,Coupling}()
    for (name, cr) in _table(raw, "couplings", where)
        w = "$where: couplings.$name"
        cr isa AbstractDict || throw(ArgumentError("$w must be a table"))
        t = _type(cr, COUPLING_SCHEMA, w)
        b = get(cr, "between", nothing)
        (b isa AbstractVector && length(b) == 2 && all(x -> x isa AbstractString, b)) ||
            throw(ArgumentError("$w: `between` must be two element names, got $(repr(b))"))
        a, c = Symbol(b[1]), Symbol(b[2])
        a == c && throw(ArgumentError("$w: an element cannot couple to itself"))
        for x in (a, c)
            haskey(elements, x) || throw(ArgumentError("$w: no element $x"))
        end
        couplings[Symbol(name)] = Coupling(Symbol(name), t, (a, c),
                                           _parse_params(cr, COUPLING_SCHEMA[t], ("type", "between"),
                                                         "couplings.$name"))
    end

    controls = Dict{Symbol,ControlLine}()
    for (name, lr) in _table(raw, "controls", where)
        w = "$where: controls.$name"
        lr isa AbstractDict || throw(ArgumentError("$w must be a table"))
        t = _type(lr, CONTROL_TYPES, w)
        spec = CONTROL_TYPES[t]
        if t == "flux_line"
            _checkkeys(lr, ("type", "M"), w)
            Mraw = get(lr, "M", nothing)
            (Mraw isa AbstractDict && !isempty(Mraw)) ||
                throw(ArgumentError("$w: `M` must be a non-empty table of element = Phi0/V"))
            M = Dict{Symbol,Param}()
            for (e, v) in Mraw
                haskey(elements, Symbol(e)) || throw(ArgumentError("$w: M names no element $e"))
                elements[Symbol(e)].type in _TUNABLE || throw(ArgumentError(
                    "$w: element $e ($(elements[Symbol(e)].type)) is not flux tunable"))
                M[Symbol(e)] = parse_param(v, spec.kind, spec.scope; where = "controls.$name.M.$e")
            end
            controls[Symbol(name)] = FluxLine(Symbol(name), M)
        else # drive_line
            _checkkeys(lr, ("type", "target", "rabi_per_amp"), w)
            tg = get(lr, "target", nothing)
            (tg isa AbstractString && haskey(elements, Symbol(tg))) ||
                throw(ArgumentError("$w: `target` must name an element, got $(repr(tg))"))
            rpa = haskey(lr, "rabi_per_amp") ?
                  parse_param(lr["rabi_per_amp"], spec.kind, spec.scope;
                              where = "controls.$name.rabi_per_amp") : nothing
            controls[Symbol(name)] = DriveLine(Symbol(name), Symbol(tg), rpa)
        end
    end

    seen = Dict{Symbol,String}()
    for (sec, names) in (("elements", keys(elements)), ("couplings", keys(couplings)),
                         ("controls", keys(controls)))
        for n in names
            haskey(seen, n) && throw(ArgumentError(
                "$where: the name $n is used in both $(seen[n]) and $sec; names must be unique"))
            seen[n] = sec
        end
    end

    return Device(chip, elements, couplings, controls)
end

# ---------------------------------------------------------------------------
# Writing and hashing
# ---------------------------------------------------------------------------

"""
    device_to_toml(d) -> Dict

The TOML tables of a device, in canonical units, every scope written out.
`parse_device(device_to_toml(d))` gives back an equal device.
"""
function device_to_toml(d::Device)
    out = Dict{String,Any}()
    isempty(d.chip) || (out["chip"] = Dict{String,Any}("name" => d.chip))
    if !isempty(d.elements)
        out["elements"] = Dict{String,Any}(
            String(n) => merge(Dict{String,Any}("type" => e.type),
                               Dict{String,Any}(String(k) => param_to_toml(p) for (k, p) in e.params))
            for (n, e) in d.elements)
    end
    if !isempty(d.couplings)
        out["couplings"] = Dict{String,Any}(
            String(n) => merge(Dict{String,Any}("type" => c.type,
                                                "between" => [String(c.between[1]), String(c.between[2])]),
                               Dict{String,Any}(String(k) => param_to_toml(p) for (k, p) in c.params))
            for (n, c) in d.couplings)
    end
    if !isempty(d.controls)
        ctl = Dict{String,Any}()
        for (n, l) in d.controls
            if l isa FluxLine
                ctl[String(n)] = Dict{String,Any}(
                    "type" => "flux_line",
                    "M" => Dict{String,Any}(String(e) => param_to_toml(p) for (e, p) in l.M))
            else
                t = Dict{String,Any}("type" => "drive_line", "target" => String(l.target))
                l.rabi_per_amp === nothing || (t["rabi_per_amp"] = param_to_toml(l.rabi_per_amp))
                ctl[String(n)] = t
            end
        end
        out["controls"] = ctl
    end
    return out
end

"""The sorted lines that define a device's parameter content (hash input)."""
function _content_lines(d::Device)
    lines = String[]
    for (n, e) in d.elements
        push!(lines, "elements.$n.type=$(e.type)")
        for (k, p) in e.params
            push!(lines, "elements.$n.$k=$(canonical_string(p))")
        end
    end
    for (n, c) in d.couplings
        push!(lines, "couplings.$n.type=$(c.type)")
        push!(lines, "couplings.$n.between=$(c.between[1]),$(c.between[2])")
        for (k, p) in c.params
            push!(lines, "couplings.$n.$k=$(canonical_string(p))")
        end
    end
    for (n, l) in d.controls
        if l isa FluxLine
            push!(lines, "controls.$n.type=flux_line")
            for (e, p) in l.M
                push!(lines, "controls.$n.M.$e=$(canonical_string(p))")
            end
        else
            push!(lines, "controls.$n.type=drive_line")
            push!(lines, "controls.$n.target=$(l.target)")
            l.rabi_per_amp === nothing ||
                push!(lines, "controls.$n.rabi_per_amp=$(canonical_string(l.rabi_per_amp))")
        end
    end
    return sort!(lines)
end

"""
    content_hash(d) -> String

SHA-256 (hex) of the device's parameter content: types, connections, beliefs,
kinds and scopes. The chip name and every `source` are provenance and are left
out, so two devices with the same parameters hash the same.
"""
content_hash(d::Device) = bytes2hex(sha256(join(_content_lines(d), "\n")))

Base.:(==)(a::Device, b::Device) =
    a.chip == b.chip && _content_lines(a) == _content_lines(b) && _sources(a) == _sources(b)

function _sources(d::Device)
    s = String[]
    for (n, e) in d.elements, (k, p) in e.params
        push!(s, "$n.$k=$(p.source)")
    end
    for (n, c) in d.couplings, (k, p) in c.params
        push!(s, "$n.$k=$(p.source)")
    end
    for (n, l) in d.controls
        if l isa FluxLine
            for (e, p) in l.M
                push!(s, "$n.M.$e=$(p.source)")
            end
        elseif l.rabi_per_amp !== nothing
            push!(s, "$n.rabi_per_amp=$(l.rabi_per_amp.source)")
        end
    end
    return sort!(s)
end

function Base.show(io::IO, d::Device)
    print(io, "Device(", isempty(d.chip) ? "unnamed" : d.chip, ": ",
          length(d.elements), " elements, ", length(d.couplings), " couplings, ",
          length(d.controls), " controls)")
end

end # module Devices
