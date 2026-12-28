"""
    SCQWeb

The web page of SCQ.jl: start a study, and look at the simulations that were run.

    studies.jl       what can be run, checking a task before it is run
    simulations.jl   one simulation = one directory, a complete case plus record.json
    scqo.jl          the latest measured values of a chip, read from the viewer of SCQO
    runner.jl        the queue, and the worker process that computes
    server.jl        the HTTP interface; the page itself is in ../static

Nothing is computed in this process except the check of a task. There is no database: the
directories are the record, and each one can be run again without the page.
"""
module SCQWeb

using SCQ, HTTP, JSON, HDF5, TOML, Dates
using PrecompileTools: @compile_workload

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))

include("studies.jl")
include("simulations.jl")
include("scqo.jl")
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
    end
end

export Config, read_config, serve, import_case

end # module SCQWeb
