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
        for s in values(W.STUDIES), m in s.measured
            m == "anchor" && continue                                # every study has it; the others name a section some example has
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
    @testset "[anchor] works in every study: the check shows the device moved onto it" begin
        r = request("transmon_spectrum")
        r = changed(r, "[sweep]" => "[anchor]\nq1 = 5.0\n\n[sweep]")
        c = W.check(r, String[], mktempdir())
        @test c["ok"]
        @test isapprox(only(e for e in c["device"]["elements"] if e["name"] == "q1")["f01"], 5.0; atol = 1e-6)
    end
    @testset "stored values become settings only where the chip stands now" begin
        d = device(open_twin(joinpath(W.DEVICES_DIR, "pair_with_coupler")))
        names = ScqoNames("chip", Dict("qa" => :q1, "qb" => :q2), Dict{String,Symbol}(), Dict("qa_qb" => :c),
                          Dict(:q1_z => ["z1", "qa"], :q2_z => ["z2", "qb"], :c_z => ["zc"]))
        here = Dict("z1" => 0.1, "z2" => -0.2, "zc" => 0.05)
        source(at, time; status = "run") = Dict{String,Any}("status" => status, "run_id" => "r$time", "timestamp" => "2026-12-28T$time:00", "idle_flux" => at)
        value(entity, field, v, s) = Dict{String,Any}("entity" => entity, "field" => field, "value" => v, "source" => s)
        x(vs...) = Dict{String,Any}("idle_flux" => Dict{String,Any}(k => Dict{String,Any}("value" => v, "from" => "store") for (k, v) in here), "values" => collect(vs))
        task = Dict{String,Any}("model" => Dict("q1" => "", "q2" => "", "c" => ""), "at" => Dict("q1_z" => 0.0), "anchor" => Dict("q1" => Dict("f01" => 5.18, "by" => "flux_offset")))
        rows(vs...; task = task, study = "cz_gate") = Dict((r["section"], r["key"]) => r for r in W.measured_settings(x(vs...), names, d, task, study))
        moved(k, v) = merge(here, Dict(k => v))

        r = rows(value("qa", "f_01_hz", 5.1e9, source(here, "08")), value("qb", "f_01_hz", 4.6e9, source(here, "08")))
        @test (r["at", "q1_z"]["now"], r["at", "q1_z"]["new"], r["at", "c_z"]["new"], r["at", "c_z"]["now"]) == (0.0, 0.1, 0.05, nothing)
        @test (r["anchor", "q1"]["now"], r["anchor", "q1"]["new"], r["anchor", "q1"]["use"]) == (5.18, 5.1, "yes")
        @test !haskey(r, ("anchor", "c"))                                  # SCQO has no frequency of the coupler

        # the qubit's own line has moved since: tens of MHz off, and the drive frequency that followed it is taken
        old = value("qa", "f_01_hz", 5.3e9, source(moved("z1", 0.02), "09"))
        a = rows(old)["anchor", "q1"]
        @test a["use"] == "no" && occursin("q1_z stood at 0.02 V, now 0.1 V", a["note"])
        a = rows(old, value("xy1.qa", "drive_freq_hz", 5.11e9, source(here, "07")))["anchor", "q1"]
        @test (a["new"], a["use"], a["field"]) == (5.11, "yes", "drive_freq_hz") && occursin("q1_z", only(a["others"])["note"])
        # another line has moved: the person decides
        a = rows(value("qa", "f_01_hz", 5.1e9, source(moved("zc", 0.0), "09")))["anchor", "q1"]
        @test a["use"] == "ask" && occursin("c_z", a["note"])
        # the newest that applies; what no run set, or whose run is not known, does not
        a = rows(value("qa", "f_01_hz", 5.1e9, source(here, "07")), value("xy1.qa", "drive_freq_hz", 5.12e9, source(here, "08")))["anchor", "q1"]
        @test a["new"] == 5.12
        @test rows(value("xy1.qa", "drive_freq_hz", 5.12e9, source(nothing, "08"; status = "manual")))["anchor", "q1"]["use"] == "no"
        @test rows(value("qa", "f_01_hz", 5.1e9, source(nothing, "08")))["anchor", "q1"]["use"] == "no"
        @test rows(value("qa", "f_01_hz", 5.1e9, source(Dict("z1" => 0.1, "z2" => -0.2), "08")))["anchor", "q1"]["use"] == "ask"    # c_z not known then

        # mist also takes the readout resonator, by the same rule
        p = device(open_twin(joinpath(W.DEVICES_DIR, "paper_q1")))
        plain = ScqoNames("chip", Dict("qa" => :q1), Dict("qa" => :r1), Dict{String,Symbol}(), Dict{Symbol,Vector{String}}())
        m = Dict((r["section"], r["key"]) => r for r in W.measured_settings(Dict("idle_flux" => Dict(), "values" => [value("qa_res", "f_dress0_hz", 4.912314931e9, source(here, "08")),
                value("qa_res", "chi_hz", 73.6e3, source(here, "08")), value("qa_res", "kappa_tot_hz", 1.2e6, source(nothing, "08"; status = "manual")), value("qa", "f_01_hz", 4.7e9, source(here, "08"))]),
            plain, p, TOML.parse(W.example("mist", "example").task), "mist"))
        @test m["field", "f_r"]["new"] == 4.912314931 && m["field", "chi"]["new"] == 7.36e-5 && m["field", "chi"]["now"] == 7.36e-5
        @test m["field", "kappa"]["use"] == "no" && m["anchor", "q1"]["new"] == 4.7

        # an element whose flux the task sets itself keeps it
        r = rows(value("qa", "f_01_hz", 5.1e9, source(here, "08")); task = merge(task, Dict("idle" => Dict("q1" => 5.0))), study = "transfer")
        @test r["at", "q1_z"]["use"] == "no" && r["anchor", "q1"]["use"] == "no" && r["at", "q2_z"]["use"] == "yes"
    end
    @testset "a twin beside its measurements, and what can be explored" begin
        d = device(open_twin(joinpath(W.DEVICES_DIR, "pair_with_coupler")))
        @test [s.id for s in W.subjects(d, [])] == ["q1", "q2", "q1 q2", "c"]                       # the coupler is no partner of its own qubits
        @test [s.id for s in W.subjects(device(open_twin(joinpath(W.DEVICES_DIR, "star_3q1r"))), [])] == ["q1", "q3", "qe", "q1 qe", "q3 qe"]
        tw = calibrated_twin()
        m = ModelSpec(q1 = Charge(15, 5), r1 = Fock(4))
        truth = predict(device(tw), :f01, :q1, OpPoint(), m)
        import_records!(tw, "run", Dict("cooldown" => "cd1"), Record[Record(:f01, [:q1], OpPoint(), truth + x, 1e-6, "cd1", Dict{String,Any}()) for x in (0.0, 0.5)])
        v = JSON.parse(JSON.json(W.twin_view(tw, "v0002")); dicttype = Dict{String,Any})
        @test (v["chip"], v["version"], [x["id"] for x in v["versions"]]) == ("paper_q1", "v0002", ["design", "v0001", "v0002"])
        ej = only(p for p in v["parameters"] if p["key"] == "q1.Ej")
        @test ej["value"] == 20.0 && ej["sigma"] == 0.1 && ej["design"]["value"] == nominal(device(tw; version = "design"), :q1, :Ej)
        @test all(r["verdict"] == "unfitted" for r in v["records"]) && v["records"][1]["predicted"] ≈ truth      # nobody said in which model it was fitted

        dev = Dict{String,Any}("kind" => "device", "name" => "pair_with_coupler")
        s = W.explore_start(dev, "q1 q2", String[])
        @test s["lines"][1]["name"] == "c_z" && s["asks"][1] == "zz q1 q2" && s["n_records"] == 0 && "q1_c.g" in [p["key"] for p in s["movable"]]
        req = Dict{String,Any}("device" => dev, "subject" => "q1 q2", "asks" => ["zz q1 q2", "f01 q1"], "at" => Dict{String,Any}("q1_z" => 0.01, "c_z" => 0.1),
                               "axis" => Dict{String,Any}("line" => "c_z", "min" => 0.0, "max" => 0.2, "points" => 3))
        x = W.explore(req, String[])
        spec = usual_spec(d, [:q1, :q2])
        @test x["here"] ≈ [predict(d, :zz, [:q1, :q2], OpPoint(q1_z = 0.01, c_z = 0.1), spec), predict(d, :f01, :q1, OpPoint(q1_z = 0.01, c_z = 0.1), spec)]
        @test x["curves"][1][2] ≈ x["here"][1] && !haskey(x, "before") && isempty(x["records"])
        req["changes"] = Dict{String,Any}("q1.Ec" => 0.16)
        y = W.explore(req, String[])
        @test y["here_before"] == x["here"] && y["before"] == x["curves"] && y["here"][2] ≈
              predict(with_params(d, Dict((:q1, :Ec) => Param(Fixed(0.16), :freq))), :f01, :q1, OpPoint(q1_z = 0.01, c_z = 0.1), spec)
        # saved, it is the same computation as a simulation
        c = W.explore_case(req, String[])
        dir = mktempdir()
        W.write_case(dir, c, String[], "")
        r = first(read_result(W.study("bias_sweep").mod.run_case(dir)))
        @test r["values"][1, :] ≈ Float64.(y["curves"][1]) && c["device"]["from"] == "devices/pair_with_coupler"
        for (k, w) in (("changes" => Dict{String,Any}("q1.Ex" => 1.0), "no parameter q1.Ex"), ("asks" => ["zz q1 q7"], "cannot ask"), ("subject" => "q7", "nothing called"), ("device" => Dict("kind" => "device", "name" => ".."), "no device"),
                       ("device" => Dict("kind" => "twin", "path" => tw.root, "version" => "v0001"), "not one of the twins"))
            @test_throws w W.explore(merge(req, Dict(k)), String[])
        end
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

"""A viewer of SCQO that knows one sample, `chip`, with one setup; `answers` maps an address to what it says."""
function with_scqo(f, answers)
    port, probe = HTTP.Sockets.listenany(HTTP.Sockets.localhost, 26000 + getpid() % 3000)
    close(probe)
    http = HTTP.serve!(HTTP.Sockets.localhost, Int(port); verbose = -1) do req
        haskey(answers, req.target) ? HTTP.Response(200, JSON.json(answers[req.target])) : HTTP.Response(404, JSON.json(Dict("detail" => startswith(req.target, "/device/old") ? "Not Found" : "no such setup")))
    end
    try
        f("http://127.0.0.1:$port/")
    finally
        close(http)
    end
end

"server" in PARTS && @testset "measured values from SCQO" begin
    at = Dict("z1" => 0.1, "z2" => -0.2, "zc" => 0.05)
    stored = Dict("schema" => 1, "device" => "chip", "cooldown" => "cd2", "setup" => "main", "read_at" => "2026-12-28T20:00:00+08:00",
        "idle_flux" => Dict(k => Dict("value" => v, "from" => "store") for (k, v) in at),
        "values" => [Dict("entity" => q, "field" => "f_01_hz", "value" => f, "unit" => "Hz", "source" => Dict("status" => "run", "run_id" => "r-$q", "timestamp" => "2026-12-28T08", "idle_flux" => at)) for (q, f) in (("qa", 5.1e9), ("qb", 4.6e9))])
    setup(c, active, last) = Dict("cooldown" => c, "setup" => "main", "backend" => "qm", "active" => active, "latest_run" => nothing, "latest_run_at" => last)
    answers = Dict("/device/chip/setups.json" => Dict("schema" => 1, "device" => "chip", "setups" => [setup("cd1", false, "2026-12-29"), setup("cd2", true, "2026-12-28")]),
        "/setup/chip/cd2/main/values.json" => stored, "/setup/chip/cd3/main/values.json" => merge(stored, Dict("schema" => 2)))
    with_scqo(answers) do scqo
        dir = joinpath(mktempdir(), "twin")
        tw = init_twin(dir, TOML.parsefile(joinpath(W.DEVICES_DIR, "pair_with_coupler", "design.toml")))
        write(joinpath(dir, "scqo.toml"), "device = \"chip\"\n[elements]\nqa = \"q1\"\nqb = \"q2\"\n[flux_lines]\nq1_z = [\"z1\"]\nq2_z = [\"z2\"]\nc_z = [\"zc\"]\n")
        data = mktempdir()
        cfg = Config(; data, twins = [tw.root], scqo = Dict("lab" => scqo, "gone" => "http://127.0.0.1:9"))
        answer = W.handler(cfg, W.Runner(data, 1))
        ask(p, b = nothing) = (reply = answer(HTTP.Request(b === nothing ? "GET" : "POST", p, ["Host" => "localhost", "Content-Type" => "application/json"], b === nothing ? "" : JSON.json(b)));
                               (reply.status, JSON.parse(String(reply.body); dicttype = Dict{String,Any})))
        @test ask("/api/twins")[2][1]["scqo"] == "chip"
        x = ask("/api/setups?sample=chip")[2]
        @test [(s["cooldown"], s["source"]) for s in x["setups"]] == [("cd2", "lab"), ("cd1", "lab")]           # the active cooldown first
        @test occursin("gone", only(x["errors"]))
        @test any(contains("older than this page needs"), ask("/api/setups?sample=old")[2]["errors"])       # what a viewer before 7.6.0 answers
        base = merge(request("cz_gate"), Dict("device" => Dict("kind" => "twin", "path" => tw.root, "version" => "design"), "names" => Dict("twin" => tw.root)))
        from(c) = Dict("source" => "lab", "cooldown" => c, "setup" => "main")
        code, m = ask("/api/measured", merge(base, Dict("from" => from("cd2"))))
        @test code == 200 && Dict((r["section"], r["key"]) => r["new"] for r in m["rows"]) ==
              Dict(("at", "q1_z") => 0.1, ("at", "q2_z") => -0.2, ("at", "c_z") => 0.05, ("anchor", "q1") => 5.1, ("anchor", "q2") => 4.6)
        for (c, why) in (("cd9", "no such setup"), ("cd3", "form 2"))
            code, e = ask("/api/measured", merge(base, Dict("from" => from(c))))
            @test code == 400 && occursin(why, e["error"])
        end
        # what was used, and the whole answer, stay with the simulation; a later one can ask again from it
        code, r = ask("/api/simulations", merge(base, Dict("measured" => merge(m, Dict("used" => m["rows"])))))
        @test code == 200
        rec = W.read_record(joinpath(data, r["id"]))["measured"]
        @test (rec["source"], rec["cooldown"], rec["read_at"], length(rec["used"])) == ("lab", "cd2", "2026-12-28T20:00:00+08:00", 5)
        @test JSON.parsefile(joinpath(data, r["id"], "measured.json"))["values"][1]["value"] == 5.1e9
        s = ask("/api/start?simulation=$(r["id"])")[2]
        @test s["sample"] == "chip" && s["setup"] == from("cd2")
        again = merge(request("cz_gate"), Dict("task" => s["task"], "device" => Dict{String,Any}("kind" => "text", "text" => s["device"]["text"], "from" => ""), "names" => Dict("simulation" => r["id"]), "from" => from("cd2")))
        @test ask("/api/measured", again)[1] == 200
        again["device"]["names"], again["based_on"] = again["names"], r["id"]
        id = ask("/api/simulations", again)[2]["id"]
        @test ask("/api/simulations/$id")[2]["names"]
        rm(joinpath(data, id, "device", "scqo.toml"))                       # one from before the names were copied
        @test !ask("/api/simulations/$id")[2]["names"]                      # it was typed in: nothing says which chip it is
        write(joinpath(data, id, "device", "scqo.toml"), "device = \"chip\"\n")
        rm(joinpath(data, r["id"], "device", "scqo.toml"))
        @test ask("/api/simulations/$(r["id"])")[2]["names"]                # its twin still says it
        kept = merge(base, Dict("device" => Dict("kind" => "simulation", "id" => r["id"])))
        @test isfile(joinpath(data, ask("/api/simulations", kept)[2]["id"], "device", "scqo.toml"))
        q1 = only(e for e in ask("/api/simulations/$(r["id"])")[2]["device"]["elements"] if e["name"] == "q1")
        c = open_case(joinpath(data, r["id"]); sections = ("gate", "search", "map"))
        f01(d) = only(e for e in W.summary(d, c.op)["elements"] if e["name"] == "q1")["f01"]
        @test q1["f01"] == f01(c.device) && abs(q1["f01"] - f01(device(c.twin))) > 1e-3        # moved onto its [anchor]
        @test isfile(joinpath(data, id, "device", "scqo.toml")) && W.read_record(joinpath(data, id))["based_on"] == r["id"]
        @test ask("/api/measured", merge(again, Dict("names" => Dict("twin" => FIXTURE))))[1] == 400               # only twins of this server
    end
    f = joinpath(mktempdir(), "c.toml")
    write(f, "[scqo]\nlab = \"127.0.0.1:8080\"\n")
    @test_throws "must be an address" read_config(f)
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
