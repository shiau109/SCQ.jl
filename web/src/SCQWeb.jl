"""
    SCQWeb

The web page of SCQ.jl: start a study, and look at the simulations that were run.

    studies.jl       what can be run, checking a task before it is run
    simulations.jl   one simulation = one directory, a complete case plus record.json
    scqo.jl          the latest measured values of a chip, read from the viewer of SCQO
    explore.jl       how well a twin describes its records, and moving a bias or a parameter
    runner.jl        the queue, and the worker process that computes
    server.jl        the HTTP interface; the page itself is in ../static

Nothing is computed in this process except the check of a task and what the twin and exploration pages show. There is no database: the
directories are the record, and each one can be run again without the page.
"""
module SCQWeb

using SCQ, HTTP, JSON, HDF5, TOML, Dates
using PrecompileTools: @compile_workload

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))

include("studies.jl")
include("simulations.jl")
include("scqo.jl")
include("explore.jl")
include("runner.jl")
include("server.jl")

# Answer the requests a first visit makes once while the package is compiled, so that the visitor does not
# wait for it. Nothing is computed and nothing stays on the disk.
@compile_workload begin
    mktempdir() do data
        twin = joinpath(DEVICES_DIR, "paper_q1")
        answer = handler(Config(; data, twins = [twin]), Runner(data, 1))
        get(p) = answer(HTTP.Request("GET", p, ["Host" => "localhost"]))
        foreach(get, ("/", "/static/app.js", "/api/info", "/api/studies", "/api/twins", "/api/twin?path=$(HTTP.escapeuri(twin))&version=design",
                      "/api/simulations", "/api/start?study=transmon_spectrum&example=example"))
        x = example("transmon_spectrum", "example")
        answer(HTTP.Request("POST", "/api/check", ["Host" => "localhost", "Content-Type" => "application/json"],
            JSON.json(Dict("study" => "transmon_spectrum", "task" => x.task, "device" => Dict("kind" => "text", "text" => x.device, "from" => x.from)))))
        # the twin and exploration pages: a twin with records, and a pair with its coupler
        demo = joinpath(ROOT, "test", "fixtures", "twin_demo")
        isdir(demo) && JSON.json(twin_view(open_twin(demo), "design"))
        dev = Dict("kind" => "device", "name" => "pair_with_coupler")
        for id in ("q1", "q1 q2")
            s = JSON.parse(JSON.json(explore_start(dev, id, String[])); dicttype = Dict{String,Any})
            r = Dict{String,Any}("device" => dev, "subject" => id, "at" => Dict{String,Any}("c_z" => 0.2), "asks" => s["asks"], "changes" => Dict{String,Any}("q1.Ec" => 0.15),
                                 "axis" => Dict{String,Any}("line" => "q1_z", "min" => 0.0, "max" => 0.1, "points" => 5))
            JSON.json(explore(r, String[]))
            explore_case(r, String[])
        end
    end
end

export Config, read_config, serve, import_case

end # module SCQWeb
