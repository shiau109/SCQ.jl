# One simulation is one directory below the data directory, and a complete case:
#
#   record.json    what it is, who asked, where the parameters came from, how it went
#   task.toml      the task; [twin] points at the copy beside it
#   device/        the parameters as they were: a twin directory without its records
#   measured.json  when measured values were taken from SCQO: its whole answer, as it was
#   log.txt        what the study printed
#   output/        results and figures, as the study writes them
#
# Only the title and the note change after a simulation has ended.

const SCHEMA = 1
const RECORD = "record.json"
const DEVICE = "device"
const MEASURED = "measured.json"
const ACTIVE = ("queued", "running")

_stamp(t = now()) = Dates.format(t, dateformat"yyyy-mm-ddTHH:MM:SS")

read_record(dir) = JSON.parsefile(joinpath(dir, RECORD); dicttype = Dict{String,Any})

"""Replace a file at once, so that a reader never sees half of it."""
function _write(path, text)
    tmp = path * ".tmp"
    write(tmp, text)
    mv(tmp, path; force = true)
    return path
end

write_record(dir, r) = _write(joinpath(dir, RECORD), JSON.json(r, 2))

"""A new empty directory `<data>/<time>-<study>`, and its name."""
function new_directory(data, name)
    mkpath(data)
    base = Dates.format(now(), dateformat"yyyymmdd-HHMMSS") * "-" * name
    for n in 1:1000
        id = n == 1 ? base : "$base-$n"
        dir = joinpath(data, id)
        ispath(dir) && continue
        mkdir(dir)
        return id, dir
    end
    error("cannot make a directory in $data")
end

# ---------------------------------------------------------------------------
# The device of a simulation
# ---------------------------------------------------------------------------

"""Copy what the chip is called in SCQO, so that a later simulation can ask for its values again."""
copy_names(src, dst) = isfile(joinpath(src, "scqo.toml")) && cp(joinpath(src, "scqo.toml"), joinpath(dst, "scqo.toml"))

"""Copy what a version of a twin needs: the design, the version and its ancestors (they hold the uncertainties)."""
function copy_twin(tw::Twin, version, dst)
    mkpath(dst)
    cp(joinpath(tw.root, "design.toml"), joinpath(dst, "design.toml"))
    v = String(version)
    while v != "design"
        mkpath(joinpath(dst, "versions"))
        cp(joinpath(tw.root, "versions", "$v.toml"), joinpath(dst, "versions", "$v.toml"))
        v = version_info(tw, v)["parent"]
    end
    write(joinpath(dst, "HEAD"), version * "\n")
    copy_names(tw.root, dst)
    return open_twin(dst)
end

"""
Write the `device/` of a new case from a request and return its record entry. `req["kind"]` is

- `"text"`: `text` holds a design; `from` says what it was made from (shown, not interpreted);
- `"twin"`: `path` and `version` of a twin the server lists;
- `"simulation"`: the device of simulation `id`, unchanged.
"""
function write_device(dir, req, twins, data)
    dst = joinpath(dir, DEVICE)
    kind = get(req, "kind", "")
    if kind == "text"
        text, from = String(req["text"]), String(get(req, "from", ""))
        d = parse_device(TOML.parse(text); where = "device")
        mkpath(dst)
        write(joinpath(dst, "design.toml"), text)
        open_twin(dst)
        names = get(req, "names", Dict{String,Any}())            # a changed twin still has its names in SCQO
        if haskey(names, "twin")
            names["twin"] in twins && copy_names(names["twin"], dst)
        elseif haskey(names, "simulation")
            old = names_directory(data, names["simulation"], twins)
            old === nothing || copy_names(old, dst)
        end
        example = joinpath(ROOT, from, "design.toml")
        same = startswith(from, "devices/") && !occursin("..", from) && isfile(example) &&
               content_hash(d) == content_hash(parse_device(TOML.parsefile(example)))
        return Dict{String,Any}("chip" => d.chip, "source" => same ? "example" : "typed", "from" => from,
                                "version" => "design", "hash" => content_hash(d))
    elseif kind == "twin"
        path, version = String(req["path"]), String(req["version"])
        path in twins || throw(ArgumentError("$path is not one of the twins of this server"))
        tw = open_twin(path)
        d = device(tw; version)
        copy_twin(tw, version, dst)
        return Dict{String,Any}("chip" => d.chip, "source" => "twin", "from" => path, "version" => version, "hash" => content_hash(d))
    elseif kind == "simulation"
        old = simulation_dir(data, req["id"])
        cp(joinpath(old, DEVICE), dst)
        named = names_directory(data, req["id"], twins)
        named === nothing || isfile(joinpath(dst, "scqo.toml")) || copy_names(named, dst)
        return merge(read_record(old)["device"], Dict{String,Any}("simulation" => String(req["id"])))
    end
    throw(ArgumentError("device: unknown kind $(repr(kind))"))
end

"""Write `task.toml` and `device/` into `dir`; returns the device entry of the record."""
function write_case(dir, req, twins, data)
    entry = write_device(dir, req["device"], twins, data)
    task = String(req["task"])
    haskey(TOML.parse(task), "twin") && throw(ArgumentError("the device is chosen above: remove [twin] from the settings"))
    ls = _lines(task)
    top = something(findfirst(l -> _header(l) !== nothing, ls), length(ls) + 1)
    # keep the opening comment on top; a comment that belongs to the first section stays with it
    while top > 1 && startswith(ls[top-1], "#") && any(l -> isempty(strip(l)), ls[1:top-1])
        top -= 1
    end
    twin = ["[twin]", "path    = \"$DEVICE\"", "version = \"$(entry["version"])\"", ""]
    write(joinpath(dir, "task.toml"), join(vcat(ls[1:top-1], twin, ls[top:end]), "\n"))
    return entry
end

"""
Check a request without computing it: `ok`, `error` (with the `part` it is in) and the summary of
the device at the operating point of the task.
"""
function check(req, twins, data)
    out = Dict{String,Any}("ok" => false)
    mktempdir() do dir
        part = "device"
        try
            write_device(dir, req["device"], twins, data)
            d = device(open_twin(joinpath(dir, DEVICE)))
            out["device"] = summary(d)
            part = "task"
            rm(joinpath(dir, DEVICE); recursive = true)
            write_case(dir, req, twins, data)
            op = OpPoint(get(TOML.parse(String(req["task"])), "at", Dict{String,Any}()))
            resolve(d, op)
            out["device"] = summary(d, op)
            k = study(req["study"]).mod.read_case(dir)
            out["device"] = summary(k.c.device, op)              # moved onto [anchor], when there is one
            out["ok"] = true
        catch err
            err isa InterruptException && rethrow()
            out["error"], out["part"] = replace(message(err), dir * Base.Filesystem.path_separator => "", dir => ""), part
        end
    end
    return out
end

# ---------------------------------------------------------------------------
# Finding and reading
# ---------------------------------------------------------------------------

struct NotFound <: Exception
    msg::String
end
Base.showerror(io::IO, e::NotFound) = print(io, e.msg)

"""The directory of simulation `id`; the name is checked, so it cannot leave the data directory."""
function simulation_dir(data, id)
    occursin(r"^[0-9A-Za-z_-]+$", id) || throw(NotFound("not a simulation: $(repr(id))"))
    dir = joinpath(data, id)
    isfile(joinpath(dir, RECORD)) || throw(NotFound("no simulation $id"))
    return dir
end

simulation_ids(data) = isdir(data) ? [d for d in readdir(data) if isfile(joinpath(data, d, RECORD))] : String[]

"""Every file below `output/`, as paths relative to the simulation with `/`, and their sizes."""
function output_files(dir)
    out = Tuple{String,Int}[]
    root = joinpath(dir, "output")
    isdir(root) || return out
    for (d, _, fs) in walkdir(root), f in fs
        p = joinpath(d, f)
        push!(out, (replace(relpath(p, dir), "\\" => "/"), filesize(p)))
    end
    return sort!(out)
end

_short_value(x::Union{AbstractString,Bool,Integer}) = x
_short_value(x::Real) = isfinite(x) ? x : string(x)
_short_value(x::AbstractVector) = length(x) <= 6 ? _short_value.(x) : nothing
_short_value(_) = nothing

"""The datasets of an HDF5 file: name, size, unit, and the value when it is short."""
function datasets(path)
    out = Dict{String,Any}[]
    visit(g, prefix) = for k in keys(g)
        x = g[k]
        if x isa HDF5.Dataset
            n = size(x)
            a = attributes(x)
            push!(out, Dict{String,Any}("name" => prefix * k, "size" => collect(n),
                "unit" => haskey(a, "unit") ? read(a["unit"]) : "", "value" => prod(n) <= 6 ? _short_value(read(x)) : nothing))
        elseif x isa HDF5.Group
            visit(x, prefix * k * "/")
        end
    end
    h5open(f -> visit(f, ""), path, "r")
    return out
end

"""The last `n` bytes of a text file, from a line start."""
function tail(path, n = 60_000)
    isfile(path) || return ""
    s = open(path) do io
        size = filesize(io)
        size > n && seek(io, size - n)
        size > n && readline(io)
        read(io, String)
    end
    return isvalid(s) ? s : String(map(c -> isvalid(c) ? c : '?', collect(s)))
end

"""Everything the page of one simulation shows."""
function details(data, id; twins = String[], max_files = 200)
    dir = simulation_dir(data, id)
    r = read_record(dir)
    out = Dict{String,Any}("record" => r, "directory" => abspath(dir), "log" => tail(joinpath(dir, "log.txt")),
                           "task" => without_twin(read(joinpath(dir, "task.toml"), String)))
    try
        d = device(open_twin(joinpath(dir, DEVICE)); version = r["device"]["version"])
        out["device_text"] = device_text(d)
        c = open_case(dir; sections = setdiff(keys(TOML.parsefile(joinpath(dir, "task.toml"))), ("twin", "model", "at", "anchor")))
        out["device"] = summary(c.device, c.op)                  # moved onto [anchor], as it was computed
        out["names"] = names_directory(data, id, twins) !== nothing
    catch err
        out["device_error"] = message(err)
    end
    files = output_files(dir)
    out["n_files"], out["bytes"] = length(files), sum(last, files; init = 0)
    out["figures"] = first.(filter(f -> endswith(f[1], ".png"), files))
    out["files"] = [Dict("path" => p, "bytes" => n) for (p, n) in first(files, max_files)]
    results = joinpath(dir, "output", "results.h5")
    if isfile(results) && !(r["status"] in ACTIVE)
        out["datasets"] = datasets(results)
    end
    return out
end

"""The first figure of a finished simulation, for the list."""
function thumbnail(dir)
    for (p, _) in output_files(dir)
        endswith(p, ".png") && return p
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Results from the command line
# ---------------------------------------------------------------------------

"""The study whose `read_case` accepts the case in `dir`: each one refuses sections it does not know."""
function which_study(dir)
    ok, why = String[], String[]
    for s in sort!(collect(keys(STUDIES)))
        try
            STUDIES[s].mod.read_case(dir)
            push!(ok, s)
        catch err
            push!(why, "  $s: $(message(err))")
        end
    end
    length(ok) == 1 && return ok[1]
    throw(ArgumentError(isempty(ok) ? "no study accepts this case:\n" * join(why, "\n") : "several studies accept this case: $(join(ok, ", ")); name one"))
end

"""The provenance attributes of the first result file of a case, as text."""
function _result_attributes(dir)
    for (p, _) in output_files(dir)
        endswith(p, ".h5") || continue
        a = h5open(f -> Dict(k => string(read(attributes(f)[k])) for k in keys(attributes(f)) if k in ("twin_hash", "created", "version")), joinpath(dir, p), "r")
        haskey(a, "twin_hash") && return a, joinpath(dir, p)
    end
    throw(ArgumentError("$dir has no results (output/*.h5)"))
end

"""
    import_case(data, case; study = nothing, title = "", note = "") -> id

Copy a case that was run from the command line, with its output, into the data directory. What was not
recorded then (the code version, how long it took) stays empty. The case must still find its twin; if
the twin is no longer what the results were computed from, that is noted, because the copied parameters
are then not those of the run.
"""
function import_case(data, case; study = nothing, title = "", note = "")
    src = abspath(case)
    a, file = _result_attributes(src)
    name = study === nothing ? which_study(src) : SCQWeb.study(study).name
    t = TOML.parsefile(joinpath(src, "task.toml"))["twin"]
    tw = open_twin(isabspath(t["path"]) ? t["path"] : joinpath(src, t["path"]))
    version = String(get(t, "version", head(tw)))
    d = device(tw; version)
    created = get(a, "created", _stamp(Dates.unix2datetime(mtime(file))))
    id, dir = new_directory(data, name)
    cp(joinpath(src, "output"), joinpath(dir, "output"))
    copy_twin(tw, version, joinpath(dir, DEVICE))
    write(joinpath(dir, "task.toml"), replace(read(joinpath(src, "task.toml"), String), r"(?m)^(\s*path\s*=\s*)\"[^\"]*\"" => SubstitutionString("\\1\"$DEVICE\""); count = 1))
    h = content_hash(d)
    entry = Dict{String,Any}("chip" => d.chip, "source" => "twin", "from" => tw.root, "version" => version, "hash" => h)
    h == a["twin_hash"] || (entry["warning"] = "The twin has changed since this was computed: these are not the parameters of the run.")
    write_record(dir, Dict{String,Any}("schema" => SCHEMA, "id" => id, "study" => name, "title" => title, "note" => note,
        "by" => "", "via" => "import", "imported_from" => src, "created" => created, "status" => "done", "device" => entry))
    return id
end
