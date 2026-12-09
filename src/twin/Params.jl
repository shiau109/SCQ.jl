"""
    Params

Parameters of the digital twin: a belief (what is known about the value), a
unit kind, a source and a scope. Also the unit conversion at the file
boundary. See docs/design/digital_twin.md, sec. 3.1 and 4.

Canonical units, in files and in memory: cyclic GHz, ns, Phi0, V, Phi0/V,
dimensionless. Angular units are refused at the boundary: the factor 2pi is
applied in exactly one place, when frequencies enter a Hamiltonian.
"""
module Params

export Belief, Fixed, Gaussian, Interval, Param,
       nominal, hasnominal, spread,
       UNIT_KINDS, CANONICAL_UNIT, SCOPES, to_canonical,
       parse_param, param_to_toml, canonical_string

# ---------------------------------------------------------------------------
# Beliefs
# ---------------------------------------------------------------------------

"""What is known about a parameter's value: `Fixed`, `Gaussian` or `Interval`."""
abstract type Belief end

"""An exactly known value (an assumption, or a value fixed on purpose)."""
struct Fixed <: Belief
    value::Float64
    function Fixed(value::Real)
        isfinite(value) || throw(ArgumentError("Fixed value must be finite, got $value"))
        new(Float64(value))
    end
end

"""A value known to within a standard deviation `sigma` (design value, calibration result)."""
struct Gaussian <: Belief
    mean::Float64
    sigma::Float64
    function Gaussian(mean::Real, sigma::Real)
        isfinite(mean) || throw(ArgumentError("Gaussian mean must be finite, got $mean"))
        (isfinite(sigma) && sigma >= 0) ||
            throw(ArgumentError("Gaussian sigma must be finite and >= 0, got $sigma"))
        new(Float64(mean), Float64(sigma))
    end
end

"""
A value known only to lie in `[lo, hi]` (an uncontrolled parameter such as ng).
It has no nominal value: something must fix it, sweep it or marginalize it.
"""
struct Interval <: Belief
    lo::Float64
    hi::Float64
    function Interval(lo::Real, hi::Real)
        (isfinite(lo) && isfinite(hi)) ||
            throw(ArgumentError("Interval bounds must be finite, got [$lo, $hi]"))
        lo <= hi || throw(ArgumentError("Interval needs lo <= hi, got [$lo, $hi]"))
        new(Float64(lo), Float64(hi))
    end
end

Base.:(==)(a::Fixed, b::Fixed) = a.value == b.value
Base.:(==)(a::Gaussian, b::Gaussian) = a.mean == b.mean && a.sigma == b.sigma
Base.:(==)(a::Interval, b::Interval) = a.lo == b.lo && a.hi == b.hi

"""
    nominal(b::Belief; name = "")

The single value a model uses: the value of a `Fixed`, the mean of a `Gaussian`.
An `Interval` has none and throws: an uncertain parameter is never collapsed
silently.
"""
nominal(b::Fixed; name::AbstractString = "") = b.value
nominal(b::Gaussian; name::AbstractString = "") = b.mean
function nominal(b::Interval; name::AbstractString = "")
    what = isempty(name) ? "this parameter" : name
    throw(ArgumentError(
        "$what is only known to lie in [$(b.lo), $(b.hi)] and has no nominal value: " *
        "fix it in the operating point, sweep it, or marginalize it"))
end

"""Whether `nominal` returns a value (false only for an `Interval`)."""
hasnominal(b::Belief) = !(b isa Interval)

"""Standard deviation of the belief: 0, sigma, or that of a uniform distribution on the interval."""
spread(b::Fixed) = 0.0
spread(b::Gaussian) = b.sigma
spread(b::Interval) = (b.hi - b.lo) / sqrt(12)

# ---------------------------------------------------------------------------
# Units
# ---------------------------------------------------------------------------

"""Accepted file units per unit kind, as factors to the canonical unit."""
const UNIT_KINDS = Dict{Symbol,Dict{String,Float64}}(
    :freq             => Dict("GHz" => 1.0, "MHz" => 1e-3, "kHz" => 1e-6, "Hz" => 1e-9),
    :time             => Dict("ns" => 1.0, "us" => 1e3, "ms" => 1e6, "s" => 1e9),
    :flux             => Dict("Phi0" => 1.0),
    :voltage          => Dict("V" => 1.0, "mV" => 1e-3),
    :flux_per_voltage => Dict("Phi0/V" => 1.0, "Phi0/mV" => 1e3),
    :none             => Dict("" => 1.0),
)

"""The canonical unit of each kind (what a plain number in a file means)."""
const CANONICAL_UNIT = Dict{Symbol,String}(
    :freq => "GHz", :time => "ns", :flux => "Phi0", :voltage => "V",
    :flux_per_voltage => "Phi0/V", :none => "",
)

const _ANGULAR = ("rad/ns", "rad/s", "rad/us", "2pi*GHz", "2piGHz", "GHz*2pi")

"""The scopes a parameter can have: when it must be calibrated again."""
const SCOPES = (:chip, :cooldown)

"""
    to_canonical(x, unit, kind) -> Float64

Convert `x` given in `unit` to the canonical unit of `kind`.
"""
function to_canonical(x::Real, unit::AbstractString, kind::Symbol)
    haskey(UNIT_KINDS, kind) || throw(ArgumentError("unknown unit kind :$kind"))
    if unit in _ANGULAR
        throw(ArgumentError(
            "angular unit \"$unit\" is not accepted in files: write cyclic frequency " *
            "(GHz, MHz, ...); the factor 2pi is applied when the Hamiltonian is assembled"))
    end
    table = UNIT_KINDS[kind]
    haskey(table, unit) || throw(ArgumentError(
        "unit \"$unit\" is not a $(kind) unit; accepted: " *
        join(sort!(collect(keys(table))), ", ")))
    return Float64(x) * table[unit]
end

# ---------------------------------------------------------------------------
# Param
# ---------------------------------------------------------------------------

"""
    Param(belief, kind, source, scope)

One twin parameter. `kind` is a unit kind (`keys(UNIT_KINDS)`); the belief is
in the canonical unit of that kind. `source` says where the value came from
("EM:<path>@<commit>", "calib:v0005", ...); `scope` is `:chip` or `:cooldown`.
"""
struct Param
    belief::Belief
    kind::Symbol
    source::String
    scope::Symbol
    function Param(belief::Belief, kind::Symbol, source::AbstractString, scope::Symbol)
        haskey(UNIT_KINDS, kind) || throw(ArgumentError("unknown unit kind :$kind"))
        scope in SCOPES || throw(ArgumentError("scope must be one of $(SCOPES), got :$scope"))
        new(belief, kind, String(source), scope)
    end
end

Param(belief::Belief, kind::Symbol; source::AbstractString = "", scope::Symbol = :chip) =
    Param(belief, kind, source, scope)

Base.:(==)(a::Param, b::Param) =
    a.belief == b.belief && a.kind == b.kind && a.source == b.source && a.scope == b.scope

nominal(p::Param; name::AbstractString = "") = nominal(p.belief; name)
hasnominal(p::Param) = hasnominal(p.belief)
spread(p::Param) = spread(p.belief)

const _PARAM_KEYS = ("value", "sigma", "range", "unit", "source", "scope")

"""
    parse_param(raw, kind, default_scope; where = "") -> Param

Read one parameter from a TOML value:

- a plain number: `Fixed`, in the canonical unit;
- `{ value = v }`: `Fixed`;
- `{ value = v, sigma = s }`: `Gaussian`;
- `{ range = [lo, hi] }`: `Interval`;

each table optionally with `unit`, `source` and `scope`. `where` names the
parameter in error messages (e.g. "elements.q1.Ec").
"""
function parse_param(raw, kind::Symbol, default_scope::Symbol; where::AbstractString = "")
    loc = isempty(where) ? "" : "$where: "
    if raw isa Bool || raw isa AbstractString
        throw(ArgumentError("$(loc)expected a number or a table, got $(repr(raw))"))
    elseif raw isa Real
        return Param(Fixed(to_canonical(raw, CANONICAL_UNIT[kind], kind)), kind, "", default_scope)
    elseif !(raw isa AbstractDict)
        throw(ArgumentError("$(loc)expected a number or a table, got $(repr(raw))"))
    end

    bad = setdiff(collect(keys(raw)), _PARAM_KEYS)
    isempty(bad) || throw(ArgumentError(
        "$(loc)unknown key(s) $(join(sort!(bad), ", ")); allowed: $(join(_PARAM_KEYS, ", "))"))

    unit = String(get(raw, "unit", CANONICAL_UNIT[kind]))
    conv(x, what) = begin
        (x isa Real && !(x isa Bool)) ||
            throw(ArgumentError("$(loc)$what must be a number, got $(repr(x))"))
        try
            to_canonical(x, unit, kind)
        catch err
            err isa ArgumentError ? throw(ArgumentError(loc * err.msg)) : rethrow()
        end
    end

    belief = if haskey(raw, "range")
        (haskey(raw, "value") || haskey(raw, "sigma")) &&
            throw(ArgumentError("$(loc)give either `range` or `value` (with optional `sigma`), not both"))
        r = raw["range"]
        (r isa AbstractVector && length(r) == 2) ||
            throw(ArgumentError("$(loc)range must be [lo, hi], got $(repr(r))"))
        lo, hi = conv(r[1], "range[1]"), conv(r[2], "range[2]")
        lo <= hi || throw(ArgumentError("$(loc)range must be [lo, hi] with lo <= hi, got $(repr(r))"))
        Interval(lo, hi)
    elseif haskey(raw, "value")
        v = conv(raw["value"], "value")
        if haskey(raw, "sigma")
            s = conv(raw["sigma"], "sigma")
            s >= 0 || throw(ArgumentError("$(loc)sigma must be >= 0, got $(raw["sigma"])"))
            Gaussian(v, s)
        else
            Fixed(v)
        end
    else
        throw(ArgumentError("$(loc)a parameter table needs `value` or `range`"))
    end

    source = get(raw, "source", "")
    source isa AbstractString || throw(ArgumentError("$(loc)source must be a string"))
    scope = Symbol(get(raw, "scope", String(default_scope)))
    scope in SCOPES || throw(ArgumentError("$(loc)scope must be one of $(join(SCOPES, ", ")), got $scope"))
    return Param(belief, kind, source, scope)
end

"""
    param_to_toml(p) -> Dict

The TOML table of a parameter, in canonical units, with its scope always
written out (version files are explicit).
"""
function param_to_toml(p::Param)
    d = Dict{String,Any}()
    b = p.belief
    if b isa Fixed
        d["value"] = b.value
    elseif b isa Gaussian
        d["value"] = b.mean
        d["sigma"] = b.sigma
    else
        d["range"] = [b.lo, b.hi]
    end
    isempty(p.source) || (d["source"] = p.source)
    d["scope"] = String(p.scope)
    return d
end

"""
    canonical_string(p) -> String

A deterministic text form of a parameter's CONTENT (belief, kind, scope), used
for hashing. The source is provenance, not content, and is left out.
"""
function canonical_string(p::Param)
    b = p.belief
    bs = b isa Fixed    ? "Fixed($(repr(b.value)))" :
         b isa Gaussian ? "Gaussian($(repr(b.mean)),$(repr(b.sigma)))" :
                          "Interval($(repr(b.lo)),$(repr(b.hi)))"
    return "$bs|$(p.kind)|$(p.scope)"
end

end # module Params
