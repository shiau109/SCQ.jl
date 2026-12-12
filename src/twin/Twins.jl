"""
    Twins

The twin of one chip, as a directory (docs/design/digital_twin.md, sec. 5):

    <dir>/
      design.toml          the prior: design, EM, fab values
      records/*.toml       imported measurements, never overwritten
      versions/vNNNN.toml  complete calibrated snapshots, never edited
      HEAD                 one line: the version studies use by default

A version file is a device in the `design.toml` schema plus a `[version]`
table of provenance. Its `hash` is the device's `content_hash`; reading a
version whose content no longer matches its hash is an error (it was edited
by hand).
"""
module Twins

using TOML, Dates
using ..Params
using ..Devices
using ..Records

export Twin, open_twin, init_twin, device, version_info, versions, head, set_head!,
       records, record_files, import_records!, commit!, next_version

const _VERSION_KEYS = ("id", "parent", "created", "method", "prior", "hash",
                       "records", "spec", "summary", "notes")

"""A twin directory. Create with `open_twin` or `init_twin`."""
struct Twin
    root::String
end

Base.show(io::IO, tw::Twin) = print(io, "Twin(\"", tw.root, "\", head = ", head(tw), ")")

_design_path(tw::Twin) = joinpath(tw.root, "design.toml")
_records_dir(tw::Twin) = joinpath(tw.root, "records")
_versions_dir(tw::Twin) = joinpath(tw.root, "versions")
_head_path(tw::Twin) = joinpath(tw.root, "HEAD")
_version_path(tw::Twin, id) = joinpath(_versions_dir(tw), "$id.toml")

"""
    open_twin(dir) -> Twin

Open an existing twin; `dir` must hold a `design.toml`, which is parsed once
here so that a broken design fails at once.
"""
function open_twin(dir::AbstractString)
    root = abspath(dir)
    tw = Twin(root)
    isfile(_design_path(tw)) || throw(ArgumentError("$root is not a twin: no design.toml"))
    device(tw; version = "design")
    h = head(tw)
    h == "design" || isfile(_version_path(tw, h)) ||
        throw(ArgumentError("$root: HEAD names $h, which has no version file"))
    return tw
end

"""
    init_twin(dir, design::AbstractDict) -> Twin

Create a new twin from a design table (the `design.toml` content). Refuses an
existing `design.toml`.
"""
function init_twin(dir::AbstractString, design::AbstractDict)
    root = abspath(dir)
    path = joinpath(root, "design.toml")
    isfile(path) && throw(ArgumentError("$path exists; a twin is initialized once"))
    parse_device(design; where = "design.toml")      # validate before writing
    mkpath(root)
    open(io -> TOML.print(io, design; sorted = true), path, "w")
    return open_twin(root)
end

"""The current version id: the content of HEAD, or "design" when there is none."""
function head(tw::Twin)
    p = _head_path(tw)
    isfile(p) || return "design"
    return String(strip(read(p, String)))
end

"""Point HEAD at version `id` (or "design")."""
function set_head!(tw::Twin, id::AbstractString)
    id == "design" || isfile(_version_path(tw, id)) ||
        throw(ArgumentError("no version $id in $(tw.root)"))
    write(_head_path(tw), id * "\n")
    return id
end

"""The calibrated version ids, oldest first."""
function versions(tw::Twin)
    d = _versions_dir(tw)
    isdir(d) || return String[]
    ids = [splitext(f)[1] for f in readdir(d) if occursin(r"^v\d{4,}\.toml$", f)]
    return sort!(ids; by = id -> parse(Int, id[2:end]))
end

"""The id the next `commit!` will use."""
function next_version(tw::Twin)
    existing = versions(tw)
    n = isempty(existing) ? 1 : parse(Int, existing[end][2:end]) + 1
    return "v" * lpad(n, 4, '0')
end

function _read_version(tw::Twin, id::AbstractString)
    path = _version_path(tw, id)
    isfile(path) || throw(ArgumentError("no version $id in $(tw.root)"))
    raw = TOML.parsefile(path)
    haskey(raw, "version") || throw(ArgumentError("$path: missing [version] table"))
    info = raw["version"]
    bad = setdiff(collect(keys(info)), _VERSION_KEYS)
    isempty(bad) || throw(ArgumentError("$path: unknown [version] key(s) $(join(sort!(bad), ", "))"))
    body = Dict{String,Any}(k => v for (k, v) in raw if k != "version")
    dev = parse_device(body; where = "versions/$id.toml")
    stored = get(info, "hash", "")
    stored == content_hash(dev) || throw(ArgumentError(
        "versions/$id.toml: its parameters no longer match its hash; version files are " *
        "never edited (calibrate again to make a new version)"))
    return dev, info
end

"""
    device(tw; version = :head) -> Device

The device of a version: `:head` (default), `"design"` (the prior), or a
version id such as `"v0003"`.
"""
function device(tw::Twin; version = :head)
    id = version === :head ? head(tw) : String(version)
    if id == "design"
        return parse_device(TOML.parsefile(_design_path(tw)); where = "design.toml")
    end
    return first(_read_version(tw, id))
end

"""The `[version]` provenance table of a version id."""
version_info(tw::Twin, id::AbstractString) = last(_read_version(tw, id))

"""The record files of the twin, sorted by name."""
function record_files(tw::Twin)
    d = _records_dir(tw)
    isdir(d) || return String[]
    return sort!([joinpath(d, f) for f in readdir(d) if endswith(f, ".toml")])
end

"""
    records(tw; observable, target, cooldown) -> Vector{Record}

All records of the twin, optionally filtered (see `filter_records`).
"""
function records(tw::Twin; observable = nothing, target = nothing, cooldown = nothing)
    all_ = Record[]
    for f in record_files(tw)
        append!(all_, read_record_file(f))
    end
    return filter_records(all_; observable, target, cooldown)
end

"""
    import_records!(tw, name, source, recs) -> path

Write `recs` as `records/<name>.toml`. Each record's targets must be elements
or couplings of the design and its operating point must name only elements
and control lines. Refuses an existing file.
"""
function import_records!(tw::Twin, name::AbstractString, source::AbstractDict,
                         recs::AbstractVector{Record})
    occursin(r"^[A-Za-z0-9_.-]+$", name) ||
        throw(ArgumentError("record file name may hold letters, digits, _ . - only, got $(repr(name))"))
    dev = device(tw; version = "design")
    known = Set(vcat(element_names(dev), coupling_names(dev)))
    for (i, r) in enumerate(recs)
        for t in r.target
            t in known || throw(ArgumentError("record $i: target $t is not an element or coupling"))
        end
        for k in keys(r.at.settings)
            (haskey(dev.elements, k) || haskey(dev.controls, k)) ||
                throw(ArgumentError("record $i: operating point names $k, not an element or control line"))
        end
    end
    return write_record_file(joinpath(_records_dir(tw), name * ".toml"), source, recs)
end

"""
    commit!(tw, dev; method, parent = head(tw), records = Record[], spec = "",
            summary = Dict(), notes = "", set_head = true) -> id

Write `dev` as the next version (`v0001`, `v0002`, ...) with its provenance,
check that it reads back to the same content, and (by default) move HEAD to
it. `records` are the records the version was calibrated on; they are listed
by file and SHA-256.
"""
function commit!(tw::Twin, dev::Device; method::AbstractString,
                 parent::AbstractString = head(tw), records::AbstractVector{Record} = Record[],
                 spec::AbstractString = "", summary::AbstractDict = Dict{String,Any}(),
                 notes::AbstractString = "", set_head::Bool = true)
    parent == "design" || isfile(_version_path(tw, parent)) ||
        throw(ArgumentError("parent $parent is not a version of $(tw.root)"))
    id = next_version(tw)

    used = sort!(unique(["$(r.source["file"])#$(r.source["sha256"])" for r in records
                         if haskey(r.source, "file") && haskey(r.source, "sha256")]))
    info = Dict{String,Any}(
        "id" => id,
        "parent" => parent,
        "created" => Dates.format(now(), dateformat"yyyy-mm-ddTHH:MM:SS"),
        "method" => String(method),
        "prior" => content_hash(device(tw; version = "design")),
        "hash" => content_hash(dev),
        "records" => used,
        "spec" => String(spec),
        "summary" => Dict{String,Any}(String(k) => v for (k, v) in summary),
    )
    isempty(notes) || (info["notes"] = String(notes))

    body = device_to_toml(dev)
    body["version"] = info
    mkpath(_versions_dir(tw))
    path = _version_path(tw, id)
    isfile(path) && throw(ArgumentError("$path exists"))
    open(io -> TOML.print(io, body; sorted = true), path, "w")

    back, _ = _read_version(tw, id)          # round trip: content and hash
    content_hash(back) == info["hash"] || error("version $id did not read back to its own content")
    set_head && set_head!(tw, id)
    return id
end

end # module Twins
