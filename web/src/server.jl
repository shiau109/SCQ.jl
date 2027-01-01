# The HTTP interface. Everything is JSON except the page and the files of a simulation.

const STATIC = joinpath(ROOT, "web", "static")
const TYPES = Dict(".html" => "text/html; charset=utf-8", ".js" => "text/javascript; charset=utf-8", ".css" => "text/css; charset=utf-8",
                   ".png" => "image/png", ".toml" => "text/plain; charset=utf-8", ".txt" => "text/plain; charset=utf-8",
                   ".json" => "application/json; charset=utf-8")

"""
    Config(; data, twins = [], scqo = Dict(), host = "127.0.0.1", port = 8150, threads = half the cores)

`data`: where simulations are kept. `twins`: twin directories the page offers. `scqo`: viewers of SCQO to
read measured values from, `name => address`. The page has no login:
anyone who reaches `host:port` can start and remove simulations.
"""
Base.@kwdef struct Config
    data::String = joinpath(homedir(), "scq_simulations")
    twins::Vector{String} = String[]
    scqo::Dict{String,String} = Dict{String,String}()
    host::String = "127.0.0.1"
    port::Int = 8150
    threads::Int = max(1, div(Sys.CPU_THREADS, 2))
end

"""Read a `Config` from a TOML file; relative paths are relative to that file."""
function read_config(path)
    t = SCQ.check_keys(TOML.parsefile(path), path; optional = string.(fieldnames(Config)))
    full(p) = (q = expanduser(p); isabspath(q) ? q : normpath(joinpath(dirname(abspath(path)), q)))
    haskey(t, "data") && (t["data"] = full(t["data"]))
    haskey(t, "twins") && (t["twins"] = full.(t["twins"]))
    for (k, v) in get(t, "scqo", Dict())
        v isa AbstractString && occursin(r"^https?://[^/]+", v) || throw(ArgumentError("$path: scqo.$k must be an address such as http://127.0.0.1:8080"))
    end
    return Config(; (Symbol(k) => v for (k, v) in t)...)
end

struct Server
    config::Config
    runner::Runner
    http::Any
end

_json(x; status = 200) = HTTP.Response(status, ["Content-Type" => "application/json; charset=utf-8", "Cache-Control" => "no-store"], JSON.json(x))
_body(req) = JSON.parse(String(req.body); dicttype = Dict{String,Any})
_query(req) = HTTP.queryparams(HTTP.URI(req.target))

function _file(path; download = false)
    isfile(path) || throw(NotFound("no such file"))
    headers = ["Content-Type" => get(TYPES, splitext(path)[2], "application/octet-stream"), "Cache-Control" => "no-cache",
               "X-Content-Type-Options" => "nosniff"]
    download && push!(headers, "Content-Disposition" => "attachment; filename=\"$(basename(path))\"")
    return HTTP.Response(200, headers, read(path))
end

"""
Refuse what a page of another site could make a browser send here: a request under a foreign host name,
and a change that is not JSON (a browser asks before sending JSON to another site, and gets no answer).
"""
function _guard(handler, host)
    own = (host, "localhost", "127.0.0.1", "[::1]")
    return function (req)
        name = replace(HTTP.header(req, "Host"), r":\d+$" => "")
        host == "0.0.0.0" || name in own || return _json(Dict("error" => "unknown host name $name"); status = 403)
        req.method == "GET" || startswith(HTTP.header(req, "Content-Type"), "application/json") ||
            return _json(Dict("error" => "send JSON"); status = 415)
        try
            return handler(req)
        catch err
            err isa NotFound && return _json(Dict("error" => err.msg); status = 404)
            err isa Union{ArgumentError,TOML.ParserError,KeyError} && return _json(Dict("error" => message(err)); status = 400)
            @error "$(req.method) $(req.target)" exception = (err, catch_backtrace())
            return _json(Dict("error" => message(err)); status = 500)
        end
    end
end

# ---------------------------------------------------------------------------
# Answers
# ---------------------------------------------------------------------------

function _studies(data)
    times = Dict{String,Vector{Float64}}()
    for id in simulation_ids(data)
        r = read_record(joinpath(data, id))
        r["status"] == "done" && haskey(r, "seconds") && push!(get!(times, r["study"], Float64[]), r["seconds"])
    end
    order = ["bias_sweep", "transmon_spectrum", "qr_coupling", "qq_coupling", "idle_points", "cz_gate", "transfer", "readout_pulse_shaping", "readout_neighbours", "readout_limit", "floquet_hybridization", "mist"]
    rank(s) = something(findfirst(==(s.name), order), length(order) + 1)
    return [Dict("name" => s.name, "title" => s.title, "question" => s.question, "needs" => s.needs, "measured" => s.measured,
                 "examples" => [Dict("name" => n, "about" => headline(read(f, String))) for (n, f) in examples(s.name)],
                 "seconds" => haskey(times, s.name) ? collect(extrema(times[s.name])) : nothing)
            for s in sort!(collect(values(STUDIES)); by = s -> (rank(s), s.name))]
end

"""The name of a twin's chip in SCQO, or `nothing`."""
_sample(dir) = isfile(joinpath(dir, "scqo.toml")) ? get(TOML.parsefile(joinpath(dir, "scqo.toml")), "device", nothing) : nothing

function _twins(paths)
    return map(paths) do p
        try
            tw = open_twin(p)
            Dict("path" => p, "chip" => device(tw).chip, "head" => head(tw), "scqo" => _sample(p),
                 "versions" => [[Dict("id" => "design", "created" => "", "notes" => "design values")];
                                [Dict("id" => v, "created" => get(version_info(tw, v), "created", ""), "notes" => get(version_info(tw, v), "notes", "")) for v in versions(tw)]])
        catch err
            Dict("path" => p, "error" => message(err))
        end
    end
end

"""Where a new simulation starts: a bundled example, or an earlier simulation with its device."""
function _start(q, data, twins)
    if haskey(q, "simulation")
        dir = simulation_dir(data, q["simulation"])
        r = read_record(dir)
        d = device(open_twin(joinpath(dir, DEVICE)); version = r["device"]["version"])
        named = names_directory(data, q["simulation"], twins)
        used = get(r, "measured", nothing)               # the setup it took its measured values from, to be offered first
        return Dict("sample" => named === nothing ? nothing : _sample(named),
                    "setup" => used === nothing ? nothing : Dict(k => used[k] for k in ("source", "cooldown", "setup")), "study" => r["study"], "task" => without_twin(read(joinpath(dir, "task.toml"), String)), "title" => r["title"],
                    "device" => Dict("kind" => "simulation", "id" => q["simulation"], "text" => device_text(d), "from" => r["device"]), "summary" => summary(d))
    end
    x = example(q["study"], q["example"])
    d = parse_device(TOML.parse(x.device))
    return Dict("study" => q["study"], "task" => x.task, "title" => "",
                "device" => Dict("kind" => "text", "text" => x.device, "from" => x.from), "summary" => summary(d))
end

function _twin_device(q, twins)
    q["path"] in twins || throw(ArgumentError("$(q["path"]) is not one of the twins of this server"))
    d = device(open_twin(q["path"]); version = q["version"])
    return Dict("text" => device_text(d), "summary" => summary(d))
end

"""
Which settings the latest values of a chip would change. `names` says whose names to use (a twin or a
simulation), `from` which setup of which SCQO; the whole answer goes back, to be kept with the simulation.
"""
function _measured(req, cfg)
    names = request_names(req["names"], cfg.twins, cfg.data)
    f = req["from"]
    x = scqo_values(cfg.scqo, f["source"], names.device, f["cooldown"], f["setup"])
    d = mktempdir() do dir
        write_device(dir, req["device"], cfg.twins, cfg.data)
        t = open_twin(joinpath(dir, DEVICE))
        device(t)
    end
    return Dict("url" => cfg.scqo[f["source"]], "source" => f["source"], "values" => x,
                "rows" => measured_settings(x, names, d, TOML.parse(String(req["task"])), req["study"]))
end

function _submit(req, cfg, runner)
    study(req["study"])
    c = check(req, cfg.twins, cfg.data)
    c["ok"] || throw(ArgumentError(c["error"]))
    id, dir = new_directory(cfg.data, req["study"])
    try
        entry = write_case(dir, req, cfg.twins, cfg.data)
        extra = Dict{String,Any}()
        if get(req, "measured", nothing) !== nothing
            m = req["measured"]
            _write(joinpath(dir, MEASURED), JSON.json(m["values"], 1))
            extra["measured"] = Dict{String,Any}("source" => m["source"], "url" => m["url"], "used" => m["used"],
                (k => m["values"][k] for k in ("device", "cooldown", "setup", "read_at"))...)
        end
        based = get(req, "based_on", nothing)
        based === nothing || (simulation_dir(cfg.data, based); extra["based_on"] = based)
        write_record(dir, merge(extra, Dict{String,Any}("schema" => SCHEMA, "id" => id, "study" => req["study"],
            "title" => strip(get(req, "title", "")), "note" => strip(get(req, "note", "")), "by" => strip(get(req, "by", "")),
            "via" => "web", "created" => _stamp(), "status" => "queued", "device" => entry)))
    catch
        rm(dir; recursive = true)                    # made a moment ago, never listed
        rethrow()
    end
    enqueue!(runner, id)
    return id
end

function _list(data, runner)
    queue = lock(() -> copy(runner.queue), runner.lock)
    out = map(simulation_ids(data)) do id
        dir = joinpath(data, id)
        r = read_record(dir)
        r["thumbnail"] = r["status"] in ACTIVE ? nothing : thumbnail(dir)
        r["position"] = findfirst(==(id), queue)
        r
    end
    return sort!(out; by = r -> (r["created"], r["id"]), rev = true)
end

"""Move a simulation to `<data>/deleted/`: out of the page, not off the disk."""
function _remove(data, id)
    dir = simulation_dir(data, id)
    read_record(dir)["status"] in ACTIVE && throw(ArgumentError("cancel it first"))
    mkpath(joinpath(data, "deleted"))
    mv(dir, joinpath(data, "deleted", id))
    return nothing
end

function _annotate(runner, data, id, b)
    simulation_dir(data, id)
    SCQ.check_keys(b, "request"; optional = ("title", "note"))
    update!(runner, id, [k => String(strip(v)) for (k, v) in b])
    return nothing
end

function _simulation_file(data, req)
    m = match(r"^/files/([^/]+)/(.+)$", HTTP.URIs.unescapeuri(HTTP.URI(req.target).path))
    m === nothing && throw(NotFound("no such file"))
    root = realpath(simulation_dir(data, m[1]))
    path = joinpath(root, m[2])
    ispath(path) || throw(NotFound("no such file"))
    startswith(realpath(path), joinpath(root, "")) || throw(NotFound("no such file"))
    return _file(path; download = !(splitext(path)[2] in (".png", ".toml", ".txt", ".json")))
end

# ---------------------------------------------------------------------------
# The server
# ---------------------------------------------------------------------------

"""Every address of the page as one function from a request to an answer."""
function handler(cfg::Config, runner::Runner)
    data, stamp = cfg.data, code_stamp()
    r = HTTP.Router(_ -> throw(NotFound("no such page")))
    page = _ -> _file(joinpath(STATIC, "index.html"))
    for p in ("/", "/new", "/compare", "/twins", "/explore", "/simulation/{id}")
        HTTP.register!(r, "GET", p, page)
    end
    HTTP.register!(r, "GET", "/static/{name}", req -> begin
        n = HTTP.getparams(req)["name"]
        n in readdir(STATIC) || throw(NotFound("no such file"))
        _file(joinpath(STATIC, n))
    end)
    HTTP.register!(r, "GET", "/files/**", req -> _simulation_file(data, req))
    id(req) = HTTP.getparams(req)["id"]
    HTTP.register!(r, "GET", "/api/info", _ -> _json(Dict("version" => string(pkgversion(SCQ)), "data" => abspath(data), "host" => gethostname(),
                                                         "threads" => cfg.threads, "scqo" => sort!(collect(keys(cfg.scqo))), "changed" => code_stamp() != stamp)))
    HTTP.register!(r, "GET", "/api/setups", req -> _json(scqo_setups(cfg.scqo, _query(req)["sample"])))
    HTTP.register!(r, "POST", "/api/measured", req -> _json(_measured(_body(req), cfg)))
    HTTP.register!(r, "GET", "/api/studies", _ -> _json(_studies(data)))
    HTTP.register!(r, "GET", "/api/twins", _ -> _json(_twins(cfg.twins)))
    HTTP.register!(r, "GET", "/api/twin", req -> _json(_twin_device(_query(req), cfg.twins)))
    HTTP.register!(r, "GET", "/api/twin/view", req -> begin
        q = _query(req)
        q["path"] in cfg.twins || throw(ArgumentError("$(q["path"]) is not one of the twins of this server"))
        tw = open_twin(q["path"])
        _json(merge(twin_view(tw, get(q, "version", head(tw))), Dict("path" => q["path"])))       # as the configuration spells it
    end)
    HTTP.register!(r, "GET", "/api/devices", _ -> _json([Dict("name" => n, "subjects" => [s.id for s in subjects(device(open_twin(joinpath(DEVICES_DIR, n))), [])])
                                                         for n in readdir(DEVICES_DIR) if isdir(joinpath(DEVICES_DIR, n))]))
    HTTP.register!(r, "POST", "/api/explore/start", req -> (b = _body(req); _json(explore_start(b["device"], b["subject"], cfg.twins))))
    HTTP.register!(r, "POST", "/api/explore", req -> _json(explore(_body(req), cfg.twins)))
    HTTP.register!(r, "POST", "/api/explore/case", req -> _json(explore_case(_body(req), cfg.twins)))
    HTTP.register!(r, "GET", "/api/start", req -> _json(_start(_query(req), data, cfg.twins)))
    HTTP.register!(r, "POST", "/api/check", req -> _json(check(_body(req), cfg.twins, data)))
    HTTP.register!(r, "GET", "/api/simulations", _ -> _json(_list(data, runner)))
    HTTP.register!(r, "POST", "/api/simulations", req -> _json(Dict("id" => _submit(_body(req), cfg, runner))))
    HTTP.register!(r, "GET", "/api/simulations/{id}", req -> _json(details(data, id(req); cfg.twins)))
    HTTP.register!(r, "POST", "/api/simulations/{id}/cancel", req -> _json(Dict("cancelled" => cancel!(runner, id(req)))))
    HTTP.register!(r, "POST", "/api/simulations/{id}/remove", req -> (_remove(data, id(req)); _json(Dict("ok" => true))))
    HTTP.register!(r, "POST", "/api/simulations/{id}/annotate", req -> (_annotate(runner, data, id(req), _body(req)); _json(Dict("ok" => true))))
    return _guard(r, cfg.host)
end

"""
    serve(config; verbose = true) -> Server

Start the queue and the page. `close` ends both; a running simulation is then marked interrupted by
the next server.
"""
function serve(cfg::Config; verbose = true)
    mkpath(cfg.data)
    runner = Runner(cfg.data, cfg.threads)
    http = HTTP.serve!(handler(cfg, runner), cfg.host, cfg.port; verbose = -1)
    start!(runner)
    verbose && println("SCQ.jl simulations: http://$(cfg.host == "0.0.0.0" ? gethostname() : cfg.host):$(cfg.port)/\n  data    ",
                       abspath(cfg.data), "\n  twins   ", isempty(cfg.twins) ? "none" : join(cfg.twins, "\n          "), "\n  threads ", cfg.threads)
    flush(stdout)
    return Server(cfg, runner, http)
end

Base.close(s::Server) = (close!(s.runner); close(s.http); nothing)
Base.wait(s::Server) = wait(s.http)
