"""
    Records

Measured values, one per record: an observable of a target, at an operating
point, with sigma, cooldown and source. A record file is one imported
estimator run: a `[source]` header and a list of `[[record]]` entries. Files
are written once and never overwritten. See docs/design/digital_twin.md,
sec. 3.6 and 5.2.

`OBSERVABLE_KIND` is the list of observable names a record may carry and
their unit kinds. Their definitions (shared with scqat) are in the design
document, sec. 9; the predictors arrive with `Observables`.
"""
module Records

using TOML, SHA, Dates
using ..Params
using ..Controls: OpPoint, op_to_toml

export Record, OBSERVABLE_KIND, read_record_file, write_record_file, filter_records

"""Observable names and unit kinds. alpha = f12 - f01; kappa is the FWHM (cyclic)."""
const OBSERVABLE_KIND = Dict{Symbol,Symbol}(
    :f01    => :freq,
    :f12    => :freq,
    :alpha  => :freq,
    :f_r    => :freq,
    :chi    => :freq,
    :kappa  => :freq,
    :zz     => :freq,
    :g01    => :freq,
    :T1     => :time,
    :T2star => :time,
    :T2echo => :time,
)

"""
    Record

One measured value. `value` and `sigma` are in the canonical unit of the
observable's kind; `sigma > 0`. `target` is one or more element or coupling
names (`[:q1]`, `[:q1, :q2]` for a ZZ). `source` holds the file header plus
the file name and its SHA-256.
"""
struct Record
    observable::Symbol
    target::Vector{Symbol}
    at::OpPoint
    value::Float64
    sigma::Float64
    cooldown::String
    source::Dict{String,Any}
end

const _RECORD_KEYS = ("observable", "target", "at", "value", "sigma", "unit", "cooldown")

function _parse_record(raw, header, where)
    raw isa AbstractDict || throw(ArgumentError("$where must be a table"))
    bad = setdiff(collect(keys(raw)), _RECORD_KEYS)
    isempty(bad) || throw(ArgumentError(
        "$where: unknown key(s) $(join(sort!(bad), ", ")); allowed: $(join(_RECORD_KEYS, ", "))"))
    for k in ("observable", "target", "value", "sigma")
        haskey(raw, k) || throw(ArgumentError("$where: missing `$k`"))
    end
    obs = Symbol(raw["observable"])
    haskey(OBSERVABLE_KIND, obs) || throw(ArgumentError(
        "$where: unknown observable $obs; known: " *
        join(sort!(String.(collect(keys(OBSERVABLE_KIND)))), ", ")))
    kind = OBSERVABLE_KIND[obs]
    unit = String(get(raw, "unit", CANONICAL_UNIT[kind]))

    t = raw["target"]
    target = t isa AbstractString ? [Symbol(t)] :
             (t isa AbstractVector && !isempty(t) && all(x -> x isa AbstractString, t)) ? Symbol.(t) :
             throw(ArgumentError("$where: target must be a name or a list of names, got $(repr(t))"))

    num(x, what) = (x isa Real && !(x isa Bool) && isfinite(x)) ? x :
                   throw(ArgumentError("$where: $what must be a finite number, got $(repr(x))"))
    conv(x, what) = try
        to_canonical(num(x, what), unit, kind)
    catch err
        err isa ArgumentError && !startswith(err.msg, where) ? throw(ArgumentError("$where: " * err.msg)) : rethrow()
    end
    value = conv(raw["value"], "value")
    sigma = conv(raw["sigma"], "sigma")
    sigma > 0 || throw(ArgumentError("$where: sigma must be > 0, got $(raw["sigma"])"))

    at = haskey(raw, "at") ? OpPoint(raw["at"]) : OpPoint(Dict{Symbol,Any}())
    cooldown = String(get(raw, "cooldown", get(header, "cooldown", "")))
    isempty(cooldown) && throw(ArgumentError(
        "$where: no cooldown (give it in [source] or in the record)"))
    return Record(obs, target, at, value, sigma, cooldown, header)
end

"""
    read_record_file(path) -> Vector{Record}

Read one record file. Every record's `source` is the file's `[source]` table
plus `"file"` (the base name) and `"sha256"` (of the file's bytes).
"""
function read_record_file(path::AbstractString)
    bytes = read(path)
    raw = TOML.parse(String(copy(bytes)))
    bad = setdiff(collect(keys(raw)), ("source", "record"))
    isempty(bad) || throw(ArgumentError("$path: unknown top-level key(s) $(join(sort!(bad), ", "))"))
    header = Dict{String,Any}(get(raw, "source", Dict{String,Any}()))
    header["file"] = basename(path)
    header["sha256"] = bytes2hex(sha256(bytes))
    entries = get(raw, "record", Any[])
    entries isa AbstractVector || throw(ArgumentError("$path: `record` must be an array of tables"))
    return [_parse_record(r, header, "$(basename(path)) record $i") for (i, r) in enumerate(entries)]
end

"""
    write_record_file(path, source, records)

Write a record file. `source` is the header table (estimator, run, cooldown,
time, ...); `records` are `Record`s (their own `source` is ignored). Refuses
to overwrite: an imported record file is immutable.
"""
function write_record_file(path::AbstractString, source::AbstractDict, records::AbstractVector{Record})
    isfile(path) && throw(ArgumentError("$path exists; record files are never overwritten"))
    hdr = Dict{String,Any}(String(k) => v for (k, v) in source if !(String(k) in ("file", "sha256")))
    entries = Dict{String,Any}[]
    for r in records
        e = Dict{String,Any}(
            "observable" => String(r.observable),
            "target" => length(r.target) == 1 ? String(r.target[1]) : String.(r.target),
            "value" => r.value,
            "sigma" => r.sigma,
        )
        isempty(r.at) || (e["at"] = op_to_toml(r.at))
        if get(hdr, "cooldown", "") != r.cooldown
            e["cooldown"] = r.cooldown
        end
        push!(entries, e)
    end
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        TOML.print(io, Dict{String,Any}("source" => hdr, "record" => entries); sorted = true)
    end
    return path
end

"""
    filter_records(records; observable, target, cooldown) -> Vector{Record}

The records matching every given criterion (`nothing` matches anything).
`target` matches a record whose target list contains it.
"""
function filter_records(records::AbstractVector{Record};
                        observable = nothing, target = nothing, cooldown = nothing)
    return [r for r in records if
            (observable === nothing || r.observable == Symbol(observable)) &&
            (target === nothing || Symbol(target) in r.target) &&
            (cooldown === nothing || r.cooldown == String(cooldown))]
end

end # module Records
