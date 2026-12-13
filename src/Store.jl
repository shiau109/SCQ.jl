"""
    Store

Results on disk: HDF5 files that say where they came from and in which units,
and the rules for reusing or overwriting them. See docs/design/digital_twin.md,
sec. 11.
"""
module Store

using HDF5, SHA, TOML, Dates
using ..Twins
using ..Devices: Device, content_hash
using ..Models: ModelSpec, spec_string

export Provenance, provenance, params_hash, write_result, read_result, read_provenance,
       plan_writes, stored_hash

"""Which twin and which model a result was computed from."""
struct Provenance
    twin::String
    version::String
    twin_hash::String
    spec::String
    spec_hash::String
end

_short(s) = bytes2hex(sha256(s))[1:16]

"""
    provenance(tw, version, spec)

The hash is that of the version. A study that sweeps a parameter stores the
swept axis beside its results.
"""
provenance(tw::Twin, version::AbstractString, spec::ModelSpec) = Provenance(
    tw.root, version, content_hash(device(tw; version)), spec_string(spec), _short(spec_string(spec)))

_plain(x::AbstractDict) = Dict{String,Any}(string(k) => _plain(v) for (k, v) in x)
_plain(x::NamedTuple) = Dict{String,Any}(string(k) => _plain(v) for (k, v) in pairs(x))
_plain(x::Union{AbstractVector,Tuple,AbstractRange}) = Any[_plain(v) for v in x]
_plain(x::Union{Symbol,AbstractString}) = String(string(x))
_plain(::Nothing) = "<nothing>"
_plain(x::Union{Real}) = x
_plain(d::Device) = content_hash(d)
_plain(s::ModelSpec) = spec_string(s)

"""
    params_hash(args...) -> 16 hex digits

A stable hash of numbers, strings, tables, devices and specs. Two runs with
the same hash give the same result.
"""
function params_hash(args...)
    io = IOBuffer()
    TOML.print(io, Dict{String,Any}(string(k) => _plain(v) for (k, v) in enumerate(args)); sorted = true)
    return _short(take!(io))
end

"""
    write_result(path, prov, data; attrs = Dict())

Write an HDF5 file. `data` maps a name to `(array, unit)` (unit `""` for a
pure number, a label or an index); the unit becomes the dataset's `unit`
attribute. The provenance and `attrs` become file attributes.
"""
function write_result(path::AbstractString, p::Provenance, data::AbstractDict; attrs::AbstractDict = Dict())
    mkpath(dirname(abspath(path)))
    h5open(path, "w") do f
        a = attributes(f)
        for k in fieldnames(Provenance)
            a[string(k)] = getfield(p, k)
        end
        a["created"] = Dates.format(now(), dateformat"yyyy-mm-ddTHH:MM:SS")
        for (k, v) in attrs
            haskey(a, string(k)) && throw(ArgumentError("attribute $k is set by the store"))
            a[string(k)] = v isa Symbol ? string(v) : v
        end
        for (name, (x, unit)) in data
            f[name] = x isa AbstractArray ? collect(x) : x
            attributes(f[name])["unit"] = unit
        end
    end
    return path
end

"""`read_result(path) -> (data, units, attrs)`, three dictionaries keyed by name."""
function read_result(path::AbstractString)
    isfile(path) || throw(ArgumentError("no results at $path (run the study first)"))
    return h5open(path, "r") do f
        names = [k for k in keys(f) if f[k] isa HDF5.Dataset]
        (Dict{String,Any}(k => read(f[k]) for k in names),
         Dict{String,String}(k => haskey(attributes(f[k]), "unit") ? read(attributes(f[k])["unit"]) : "" for k in names),
         Dict{String,Any}(k => read(attributes(f)[k]) for k in keys(attributes(f))))
    end
end

function read_provenance(path::AbstractString)
    return h5open(path, "r") do f
        Provenance((read(attributes(f)[string(k)]) for k in fieldnames(Provenance))...)
    end
end

"""The `params_hash` attribute of a file, or `nothing` (no file, not HDF5, no hash)."""
function stored_hash(path::AbstractString)
    isfile(path) || return nothing
    return try
        h5open(f -> haskey(attributes(f), "params_hash") ? String(read(attributes(f)["params_hash"])) : nothing, path, "r")
    catch
        nothing
    end
end

const POLICIES = ("ask", "skip", "force")

"""
    plan_writes(files, policy; input = stdin, output = stdout) -> Set of paths to write

Decide before a sweep starts what it may write. `files` are `(path, hash)`
pairs. A missing file is written and a file with the same hash is reused.
A file with another hash is kept under `"skip"` (with a warning), replaced
under `"force"`, and asked about once for all of them under `"ask"`.
`"force"` also recomputes files that match.
"""
function plan_writes(files::AbstractVector, policy::AbstractString; input = stdin, output = stdout)
    policy in POLICIES || throw(ArgumentError("overwrite policy must be $(join(POLICIES, ", ")), got $(repr(policy))"))
    policy == "force" && return Set{String}(p for (p, _) in files)
    write = Set{String}(p for (p, _) in files if !isfile(p))
    other = [p for (p, h) in files if isfile(p) && stored_hash(p) != h]
    isempty(other) && return write
    if policy == "skip"
        @warn "keeping $(length(other)) file(s) computed with other parameters" files = other
        return write
    end
    println(output, length(other), " existing file(s) were computed with other parameters:")
    foreach(p -> println(output, "  ", p), other)
    print(output, "Overwrite all of them? [y/N] ")
    flush(output)
    lowercase(strip(readline(input))) in ("y", "yes") && union!(write, other)
    return write
end

end # module Store
