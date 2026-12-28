# Tests of the web page's server.
#
#   julia --project=web web/test/runtests.jl [cases] [server] [queue]     (default: all; they can run side by side)
#
# "cases" checks and copies without computing; the other two start a server on a free port with an empty
# data directory and run simulations through its worker. The page's own logic is tested with node:
#   node --test web/test/tasktext.test.mjs web/test/names.test.mjs

using Test, SCQ, SCQWeb, HTTP, JSON, TOML
const W = SCQWeb
const FIXTURE = joinpath(W.ROOT, "test", "fixtures", "twin_demo")
const PARTS = isempty(ARGS) ? ["cases", "server", "queue"] : ARGS

function request(study, name = first(W.examples(study))[1])
    x = W.example(study, name)
    Dict{String,Any}("study" => study, "task" => x.task, "device" => Dict("kind" => "text", "text" => x.device, "from" => x.from))
end
changed(r, pair) = (occursin(first(pair), r["task"]) || error("no $(first(pair))"); merge(r, Dict("task" => replace(r["task"], pair))))

"A twin with one calibrated version whose parent is another one, in a temporary directory."
function calibrated_twin()
    tw = init_twin(joinpath(mktempdir(), "twin"), TOML.parsefile(joinpath(W.DEVICES_DIR, "paper_q1", "design.toml")))
    d = device(tw)
    fit(value, var) = Dict("free" => ["q1.Ej"], "values" => [value], "covariance" => [[var]])
    with(value) = with_params(d, Dict((:q1, :Ej) => Param(Gaussian(value, 0.1), :freq; source = "calib")))
    commit!(tw, with(20.0); method = "test", summary = fit(20.0, 0.01))
    commit!(tw, with_params(device(tw), Dict((:q1, :Ec) => Param(Gaussian(0.21, 0.001), :freq; source = "calib"))); method = "test",
            summary = Dict("free" => ["q1.Ec"], "values" => [0.21], "covariance" => [[1e-6]]))
    return tw
end

"cases" in PARTS && @testset "cases" begin
    @testset "every study is complete and every bundled task passes the check" begin
        @test Set(keys(W.STUDIES)) == Set(s for s in readdir(W.STUDIES_DIR) if isfile(joinpath(W.STUDIES_DIR, s, "run.jl")))
        for s in keys(W.STUDIES), (n, _) in W.examples(s)
            c = W.check(request(s, n), String[], mktempdir())
            @test c["ok"] || (s, n, c["error"])
        end
        for s in values(W.STUDIES), m in s.measured                  # each names a section some example has
            @test any(haskey(TOML.parsefile(f), m) for (_, f) in W.examples(s.name))
        end
    end
    @testset "a wrong request is refused with a reason and the part it is in" begin
        r = request("transmon_spectrum")
        why(x) = (c = W.check(x, String[], mktempdir()); @test !c["ok"]; (c["part"], c["error"]))
        part, e = why(changed(r, "variable =" => "variabel ="))
        @test part == "task" && occursin("variabel", e)
        part, e = why(changed(r, "element  = \"q1\"" => "element  = \"q9\""))
        @test part == "task" && occursin("q9 is not in [model]", e)
        part, e = why(changed(r, "q1 = \"Charge" => "q9 = \"Charge"))
        @test occursin("no element q9", e) && occursin("r1", e)
        @test occursin("remove [twin]", why(merge(r, Dict("task" => "[twin]\npath = \"x\"\n" * r["task"])))[2])
        @test why(changed(r, "[sweep]" => "[sweep"))[1] == "task"
        part, e = why(merge(r, Dict("device" => Dict("kind" => "text", "text" => "[elements.q1]\ntype = \"transmon\"\nEc = \"x\"\n"))))
        @test part == "device" && occursin("Ec", e)
        @test occursin("not one of the twins", why(merge(r, Dict("device" => Dict("kind" => "twin", "path" => FIXTURE, "version" => "design"))))[2])
    end
    @testset "the text of a device holds all of it" begin
        for d in readdir(W.DEVICES_DIR; join = true)
            isdir(d) || continue
            x = device(open_twin(d))
            @test content_hash(parse_device(TOML.parse(W.device_text(x)))) == content_hash(x)
        end
        x = device(open_twin(FIXTURE))
        @test content_hash(parse_device(TOML.parse(W.device_text(x)))) == content_hash(x)
    end
    @testset "the summary at the operating point" begin
        d = device(open_twin(joinpath(W.DEVICES_DIR, "paper_q1")))
        e = only(x for x in W.summary(d)["elements"] if x["name"] == "q1")
        @test e["f01"] ≈ predict(d, :f01, :q1, OpPoint(), ModelSpec(q1 = Charge(15, 3)))
        @test e["alpha"] < 0
        unknown = with_params(d, Dict((:q1, :ng) => Param(Interval(0.0, 0.5), :none)))
        s = only(x for x in W.summary(unknown)["elements"] if x["name"] == "q1")
        ends = [predict(d, :f01, :q1, OpPoint(q1 = (ng = n,)), ModelSpec(q1 = Charge(15, 3))) for n in (0.0, 0.5)]
        @test s["f01"] ≈ sum(ends) / 2 && s["f01_spread"] ≈ abs(ends[1] - ends[2]) / 2
    end
    @testset "a case keeps the version of a twin with its uncertainties, not its records" begin
        tw, dir = calibrated_twin(), mktempdir()
        r = merge(request("transmon_spectrum"), Dict("device" => Dict("kind" => "twin", "path" => tw.root, "version" => "v0002")))
        entry = W.write_case(dir, r, [tw.root], "")
        c = open_case(dir; sections = ("sweep",))
        @test (entry["source"], c.version) == ("twin", "v0002")
        @test content_hash(c.device) == content_hash(device(tw)) == entry["hash"]
        @test content_hash.(sample_devices(c.twin, "v0002", 3)) == content_hash.(sample_devices(tw, "v0002", 3))
        @test sort(readdir(joinpath(dir, "device"))) == ["HEAD", "design.toml", "versions"]
        @test startswith(read(joinpath(dir, "task.toml"), String), "# Levels of the transmon against Ej/Ec.\n[twin]\n")
    end
    @testset "importing a case from the command line" begin
        src, data, tw = mktempdir(), mktempdir(), calibrated_twin()
        x = W.example("transmon_spectrum", "example")
        write(joinpath(src, "task.toml"), "[twin]\npath = \"$(replace(tw.root, "\\" => "/"))\"\n\n" * x.task)
        @test_throws "has no results" import_case(data, src)
        W.study("transmon_spectrum").mod.run_case(src)
        id = import_case(data, src; title = "old")
        r = W.details(data, id)
        @test r["record"]["study"] == "transmon_spectrum" && r["record"]["via"] == "import" && !haskey(r["record"], "code")
        @test r["record"]["device"]["version"] == "v0002" && !haskey(r["record"]["device"], "warning")
        @test open_case(joinpath(data, id); sections = ("sweep",)).version == "v0002"
        commit!(tw, device(tw; version = "v0001"); method = "test", summary = Dict("free" => ["q1.Ej"], "values" => [20.0], "covariance" => [[0.01]]))
        @test occursin("has changed", W.read_record(joinpath(data, import_case(data, src)))["device"]["warning"])
    end
    @testset "configuration" begin
        f = joinpath(mktempdir(), "c.toml")
        write(f, "data = \"sims\"\ntwins = [\"t\"]\n")
        @test read_config(f).data == joinpath(dirname(f), "sims") && read_config(f).host == "127.0.0.1"
        write(f, "prot = 1\n")
        @test_throws "unknown key" read_config(f)
        @test read_config(joinpath(W.ROOT, "web", "config.example.toml")).port == Config().port
    end
end

"A server on a free port with an empty data directory, and short ways to talk to it."
struct Site
    data::String
    twin::Twin
    server::W.Server
    url::String
end
function with_site(f; before = _ -> nothing)
    data, tw = mktempdir(), calibrated_twin()
    before(data)
    port, probe = HTTP.Sockets.listenany(HTTP.Sockets.localhost, 21000 + getpid() % 5000)
    close(probe)
    s = Site(data, tw, serve(Config(; data, twins = [tw.root], port = Int(port), threads = 2); verbose = false), "http://127.0.0.1:$port")
    try
        f(s)
    finally
        close(s.server)
    end
end
fetch_(s::Site, p; h = []) = HTTP.get(s.url * p, h; status_exception = false)
post(s::Site, p, b = Dict(); h = ["Content-Type" => "application/json"]) = HTTP.post(s.url * p, h, b isa String ? b : JSON.json(b); status_exception = false)
body(r) = JSON.parse(String(r.body); dicttype = Dict{String,Any})
submit(s::Site, r) = body(post(s, "/api/simulations", r))["id"]
record(s::Site, id) = W.read_record(joinpath(s.data, id))
status(s::Site, id) = record(s, id)["status"]
until(f, t = 240) = timedwait(f, t; pollint = 0.2) === :ok
ended(s::Site, id) = until(() -> !(status(s, id) in W.ACTIVE))
small(s::Site) = merge(request("transmon_spectrum"), Dict("title" => " levels ", "by" => "me", "device" => Dict("kind" => "twin", "path" => s.twin.root, "version" => "v0002")))

"What an earlier server left: a simulation that was running."
function leftover(data)
    d = mkdir(joinpath(data, "old"))
    write(joinpath(d, "task.toml"), "[model]\n")
    W.write_record(d, Dict("id" => "old", "study" => "mist", "status" => "running", "created" => "2026-01-01T00:00:00", "title" => "", "note" => "",
                           "device" => Dict("chip" => "", "source" => "typed", "version" => "design")))
end

"server" in PARTS && @testset "server" begin with_site(; before = leftover) do s
    data, tw = s.data, s.twin
    get(p; kw...) = fetch_(s, p; kw...)
    post(p, b; kw...) = Main.post(s, p, b; kw...)
    submit(r) = Main.submit(s, r)
    record(id) = Main.record(s, id)
    status(id) = Main.status(s, id)
    small = Main.small(s)
    @test status("old") == "interrupted"
    @testset "requests that are refused" begin
        @test get("/api/info"; h = ["Host" => "somewhere.example"]).status == 403
        @test post("/api/check", "{}"; h = ["Content-Type" => "text/plain"]).status == 415
        r = post("/api/simulations", changed(small, "[sweep]" => "[sweeep]"))
        @test r.status == 400 && occursin("sweeep", body(r)["error"])
        @test length(W.simulation_ids(data)) == 1                 # nothing was left of it
        @test get("/api/simulations/nothing").status == 404 && get("/nothing").status == 404
        @test post("/api/check", "not json").status in (400, 500)
    end
    @testset "a simulation from the page is the computation of the command line" begin
        a, b, c = submit(small), submit(small), submit(small)
        @test allunique((a, b, c)) && status(c) == "queued"
        @test body(post("/api/simulations/$c/cancel", Dict()))["cancelled"] && status(c) == "cancelled"
        @test post("/api/simulations/$b/remove", Dict()).status == 400   # still waiting
        @test until(() -> !(status(b) in W.ACTIVE))
        @test (status(a), status(b), status(c)) == ("done", "done", "cancelled")
        x = body(get("/api/simulations/$a"))
        @test x["record"]["title"] == "levels" && x["record"]["code"]["threads"] == 2 && isempty(x["record"]["warning"])
        @test x["figures"] == ["output/plots/transmon_spectrum.png"] && occursin("11 points", x["log"])
        @test Dict(d["name"] => d["unit"] for d in x["datasets"])["levels"] == "GHz"
        here = mktempdir()
        W.write_case(here, small, [tw.root], data)
        W.study("transmon_spectrum").mod.run_case(here)
        @test first(read_result(joinpath(here, "output", "results.h5")))["levels"] == first(read_result(joinpath(data, a, "output", "results.h5")))["levels"]
        @test W.read_record(joinpath(data, b))["seconds"] < W.read_record(joinpath(data, a))["seconds"]     # the worker stayed warm

        r = get("/files/$a/output/plots/transmon_spectrum.png")
        @test r.status == 200 && HTTP.header(r, "Content-Type") == "image/png"
        write(joinpath(data, "secret.txt"), "x")
        @test get("/files/$a/%2e%2e/secret.txt").status == 404 && get("/files/$a/..%2fsecret.txt").status == 404 && get("/files/%2e%2e/x").status == 404

        again = Dict("study" => "transmon_spectrum", "task" => body(get("/api/start?simulation=$a"))["task"], "device" => Dict("kind" => "simulation", "id" => a))
        @test body(post("/api/check", again))["ok"]
        d = mktempdir()
        @test W.write_case(d, again, String[], data)["from"] == tw.root        # still known to be the twin's
        @test content_hash.(sample_devices(open_twin(joinpath(d, "device")), "v0002", 2)) == content_hash.(sample_devices(tw, "v0002", 2))

        @test post("/api/simulations/$a/annotate", Dict("note" => "n")).status == 200 && W.read_record(joinpath(data, a))["note"] == "n"
        @test post("/api/simulations/$a/annotate", Dict("status" => "x")).status == 400
        @test post("/api/simulations/$b/remove", Dict()).status == 200 && isdir(joinpath(data, "deleted", b)) && !(b in W.simulation_ids(data))
    end
end end

"queue" in PARTS && @testset "queue" begin with_site() do s
    data, tw = s.data, s.twin
    get(p; kw...) = fetch_(s, p; kw...)
    post(p, b; kw...) = Main.post(s, p, b; kw...)
    submit(r) = Main.submit(s, r)
    record(id) = Main.record(s, id)
    status(id) = Main.status(s, id)
    small = Main.small(s)
    @testset "a failed one says why, a cancelled one stops, and the queue goes on" begin
        # passes the check, fails when it runs: no crossing in the search window
        bad = submit(changed(request("cz_gate"), "moving  = [0.0, 0.25]" => "moving  = [0.0, 0.001]"))
        @test until(() -> !(status(bad) in W.ACTIVE))
        r = record(bad)
        @test r["status"] == "failed" && !isempty(r["error"]) && !occursin("ArgumentError", r["error"])
        long = submit(changed(request("transfer", "example_steps"), "dt          = 0.05" => "dt          = 0.0000005"))
        next = submit(small)
        @test until(() -> status(long) == "running" && record(long)["phase"] == "computing")
        sleep(2)
        t = time()
        @test body(post("/api/simulations/$long/cancel", Dict()))["cancelled"]
        @test until(() -> status(long) == "cancelled", 20) && time() - t < 20
        @test !isfile(joinpath(data, long, "output", "results.h5"))
        @test until(() -> !(status(next) in W.ACTIVE)) && status(next) == "done"
    end
end end
