"""
    Controls

How the chip is operated. An `OpPoint` holds what was set, in canonical units:

- a flux line by name: its voltage (V), e.g. `q1_z = 0.012`;
- a drive line by name: `{ amp = .., freq = .. }` (amplitude in the line's
  unit, frequency in GHz) or `{ rabi = .., freq = .. }` (Omega/2pi in GHz,
  design mode);
- an element by name: physical overrides `{ flux = .. }` (Phi0) and/or
  `{ ng = .. }`.

`resolve(device, op)` turns it into a `PhysicalPoint`. A quantity that cannot
be determined (an unknown flux offset, an ng whose belief is an interval) is
kept as `Unresolved` and only throws when a computation asks for it, so a
model that does not need it is not blocked. See
docs/design/digital_twin.md, sec. 3.3 and 6.

A flux line that the OpPoint does not name is taken to be at 0 V. Within one
cooldown, the flux offset absorbs the constant contribution of lines parked
at a fixed bias.
"""
module Controls

using ..Params
using ..Devices

export OpPoint, Drive, PhysicalPoint, Unresolved, resolve, physical, flux, ng,
       op_to_toml

# ---------------------------------------------------------------------------
# OpPoint
# ---------------------------------------------------------------------------

"""
    OpPoint(settings)
    OpPoint(; q1_z = 0.012, q1 = (ng = 0.25,), ...)

What was set. Keys are control-line or element names; values are a number
(a flux-line voltage) or a set of named quantities (a drive line or an
element override). Validated against a device in `resolve`.
"""
struct OpPoint
    settings::Dict{Symbol,Any}
end

OpPoint(; kwargs...) = OpPoint(Dict{Symbol,Any}(k => _normalize(v) for (k, v) in kwargs))

_normalize(v::Real) = Float64(v)
_normalize(v::NamedTuple) = Dict{Symbol,Float64}(k => Float64(x) for (k, x) in pairs(v))
_normalize(v::AbstractDict) = Dict{Symbol,Float64}(Symbol(k) => Float64(x) for (k, x) in v)
_normalize(v) = throw(ArgumentError("an operating-point value must be a number or a table, got $(repr(v))"))

"""Build an `OpPoint` from a TOML table (string keys), e.g. a record's `at`."""
function OpPoint(raw::AbstractDict{<:AbstractString})
    s = Dict{Symbol,Any}()
    for (k, v) in raw
        (v isa Bool || v isa AbstractString) &&
            throw(ArgumentError("operating point $k: expected a number or a table, got $(repr(v))"))
        s[Symbol(k)] = _normalize(v)
    end
    return OpPoint(s)
end

Base.:(==)(a::OpPoint, b::OpPoint) = a.settings == b.settings
Base.hash(a::OpPoint, h::UInt) = hash(a.settings, hash(:OpPoint, h))    # so that `unique` and `Dict` agree with ==
Base.isempty(op::OpPoint) = isempty(op.settings)

"""The TOML table of an operating point (string keys)."""
op_to_toml(op::OpPoint) = Dict{String,Any}(
    String(k) => (v isa AbstractDict ? Dict{String,Any}(String(a) => x for (a, x) in v) : v)
    for (k, v) in op.settings)

# ---------------------------------------------------------------------------
# PhysicalPoint
# ---------------------------------------------------------------------------

"""A quantity that could not be determined, with the reason."""
struct Unresolved
    reason::String
end

"""A drive on one element: Rabi rate Omega/2pi and frequency, both cyclic GHz."""
struct Drive
    line::Symbol
    target::Symbol
    rabi::Float64
    freq::Float64
end

"""
    PhysicalPoint

The physical state of each element at an operating point: `flux` (Phi0) for a
flux-tunable element, `ng` for a transmon-like element, plus the drives.
Read with `flux(pp, e)`, `ng(pp, e)` or `physical(pp, e, q)`.
"""
struct PhysicalPoint
    values::Dict{Symbol,Dict{Symbol,Union{Float64,Unresolved}}}
    drives::Vector{Drive}
end

"""The physical quantity `q` of element `e`; throws if it could not be determined."""
function physical(pp::PhysicalPoint, e::Symbol, q::Symbol)
    vals = get(pp.values, e, nothing)
    (vals === nothing || !haskey(vals, q)) &&
        throw(ArgumentError("element $e has no physical quantity $q at this operating point"))
    v = vals[q]
    v isa Unresolved && throw(ArgumentError("$q of $e is undetermined: $(v.reason)"))
    return v
end

flux(pp::PhysicalPoint, e::Symbol) = physical(pp, e, :flux)
ng(pp::PhysicalPoint, e::Symbol) = physical(pp, e, :ng)

# ---------------------------------------------------------------------------
# resolve
# ---------------------------------------------------------------------------

_has(d::Device, e::Symbol, q::Symbol) = haskey(ELEMENT_SCHEMA[element(d, e).type], q)

"""
    resolve(device, op) -> PhysicalPoint

Validate `op` against `device` and compute each element's physical point.

Flux of a tunable element `e`:
`Phi_e = flux_offset_e + sum_l M[l][e] * V_l`, over the flux lines named in
`op` (unnamed lines are at 0 V); or the override `op[e].flux`. Giving both an
override and a voltage on a line that reaches `e` is an error.

ng: the override `op[e].ng`, else the nominal value of the element's ng.
An interval ng with no override stays `Unresolved`.
"""
function resolve(d::Device, op::OpPoint)
    overrides = Dict{Symbol,Dict{Symbol,Float64}}()
    voltages = Dict{Symbol,Float64}()
    drives = Drive[]

    for (k, v) in op.settings
        if haskey(d.controls, k)
            line = d.controls[k]
            if line isa FluxLine
                v isa Float64 || throw(ArgumentError(
                    "operating point $k: a flux line takes a voltage (a number), got $(repr(v))"))
                voltages[k] = v
            else
                push!(drives, _resolve_drive(line, v))
            end
        elseif haskey(d.elements, k)
            v isa AbstractDict || throw(ArgumentError(
                "operating point $k: an element takes a table of overrides (flux, ng), got $(repr(v))"))
            for q in keys(v)
                q in (:flux, :ng) || throw(ArgumentError(
                    "operating point $k: unknown override $q; allowed: flux, ng"))
                _has(d, k, q == :flux ? :flux_offset : :ng) || throw(ArgumentError(
                    "operating point $k: a $(element(d, k).type) has no $q"))
            end
            overrides[k] = v
        else
            throw(ArgumentError("operating point names $k, which is neither an element nor a control line"))
        end
    end

    values = Dict{Symbol,Dict{Symbol,Union{Float64,Unresolved}}}()
    for e in element_names(d)
        vals = Dict{Symbol,Union{Float64,Unresolved}}()
        ov = get(overrides, e, Dict{Symbol,Float64}())
        if _has(d, e, :flux_offset)
            vals[:flux] = _resolve_flux(d, e, ov, voltages)
        end
        if _has(d, e, :ng)
            vals[:ng] = haskey(ov, :ng) ? ov[:ng] : _nominal_or_unresolved(d, e, :ng)
        end
        values[e] = vals
    end
    return PhysicalPoint(values, drives)
end

function _resolve_flux(d::Device, e::Symbol, ov, voltages)
    lines = flux_lines_reaching(d, e)
    used = [(l, M) for (l, M) in lines if haskey(voltages, l)]
    if haskey(ov, :flux)
        isempty(used) || throw(ArgumentError(
            "operating point gives the flux of $e directly and also sets " *
            join(first.(used), ", ") * ", which reaches it; give one or the other"))
        return ov[:flux]
    end
    off = _nominal_or_unresolved(d, e, :flux_offset)
    off isa Unresolved && return off
    phi = off
    for (l, M) in used
        hasnominal(M) || return Unresolved(
            "controls.$l.M.$e is only known as an interval; fix it before using the line")
        phi += nominal(M) * voltages[l]
    end
    return phi
end

function _nominal_or_unresolved(d::Device, e::Symbol, q::Symbol)
    hasparam(d, e, q) || return Unresolved(
        "elements.$e.$q is unknown; give it in the twin or override it in the operating point")
    p = param(d, e, q)
    hasnominal(p) || return Unresolved(
        "elements.$e.$q is only known to lie in [$(p.belief.lo), $(p.belief.hi)]: " *
        "fix it in the operating point, sweep it, or marginalize it")
    return nominal(p)
end

function _resolve_drive(line::DriveLine, v)
    v isa AbstractDict || throw(ArgumentError(
        "operating point $(line.name): a drive line takes { amp, freq } or { rabi, freq }, got $(repr(v))"))
    ks = Set(keys(v))
    haskey(v, :freq) || throw(ArgumentError("operating point $(line.name): missing freq (GHz)"))
    if ks == Set((:amp, :freq))
        line.rabi_per_amp === nothing && throw(ArgumentError(
            "operating point $(line.name): amp given, but controls.$(line.name).rabi_per_amp is unknown; " *
            "give it in the twin, or give rabi (GHz) instead of amp"))
        rabi = nominal(line.rabi_per_amp; name = "controls.$(line.name).rabi_per_amp") * v[:amp]
    elseif ks == Set((:rabi, :freq))
        rabi = v[:rabi]
    else
        throw(ArgumentError("operating point $(line.name): give { amp, freq } or { rabi, freq }, got " *
                            join(sort!(String.(collect(ks))), ", ")))
    end
    return Drive(line.name, line.target, rabi, v[:freq])
end

end # module Controls
