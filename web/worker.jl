# The process that computes. Started by the server (src/runner.jl), one simulation after another:
# a line {"study", "dir"} on stdin, answers on stdout, everything the study prints in <dir>/log.txt.
# It includes the run.jl and export.jl of the study, so a simulation from the page is the same
# computation as `julia run.jl <dir>`.

using SCQ, JSON, CairoMakie

const ROOT = normpath(joinpath(@__DIR__, ".."))
const MARK = "@@scq "
const ANSWERS = stdout                      # studies print to a file; this stays the pipe to the server

answer(; kw...) = (println(ANSWERS, MARK, JSON.json(Dict(kw))); flush(ANSWERS))

git(args...) = try
    strip(read(pipeline(`git -C $ROOT $args`; stderr = devnull), String))
catch
    ""
end

const CODE = Dict("scq" => string(pkgversion(SCQ)), "commit" => git("rev-parse", "--short=10", "HEAD"),
    "modified" => !isempty(git("status", "--porcelain", "--", "src", "studies")),
    "julia" => string(VERSION), "threads" => Threads.nthreads(), "host" => gethostname())

const LOADED = Dict{Tuple{String,String},Module}()

"""The file `studies/<study>/<file>` in a module of its own, loaded once."""
function loaded(study, file)
    get!(LOADED, (study, file)) do
        m = Module(Symbol(study, "_", splitext(file)[1]))
        Core.eval(m, :(include(path) = Base.include($m, path)))
        Base.include(m, joinpath(ROOT, "studies", study, file))
        m
    end
end

call(m, name, dir) = Base.invokelatest(Base.invokelatest(getglobal, m, name), dir)

function root_cause(err)
    while true
        if err isa CompositeException && !isempty(err.exceptions)
            err = first(err.exceptions)
        elseif err isa TaskFailedException
            err = err.task.exception
        elseif err isa LoadError
            err = err.error
        else
            return err
        end
    end
end

"""Run `f`; returns "" or the error in one line, with the full one in the log."""
function guarded(f)
    try
        f()
        return ""
    catch err
        cause = root_cause(err)
        showerror(stderr, err, catch_backtrace())
        println(stderr)
        return cause isa ArgumentError ? cause.msg : sprint(showerror, cause)
    end
end

function simulate(study, dir)
    open(joinpath(dir, "log.txt"), "w") do io
        ticking = Timer(_ -> flush(io), 0.5; interval = 0.5)      # so that the page can follow the log
        try
            redirect_stdio(; stdout = io, stderr = io) do
                answer(; event = "phase", phase = "computing", code = CODE)
                error = guarded(() -> call(loaded(study, "run.jl"), :main, dir))
                warning = ""
                if isempty(error)
                    answer(; event = "phase", phase = "drawing figures")
                    problem = guarded(() -> call(loaded(study, "export.jl"), :plot_results, dir))
                    isempty(problem) || (warning = "The results are complete, but a figure could not be drawn: " * problem)
                end
                flush(io)
                answer(; event = "end", ok = isempty(error), error, warning)
            end
        finally
            close(ticking)
        end
    end
end

# The reader has a thread of its own: when the server is gone, this process ends at once instead of
# finishing a computation that nobody will record.
const JOBS = Channel{Dict{String,Any}}(1)
Threads.@spawn :interactive begin
    while !eof(stdin)
        put!(JOBS, JSON.parse(readline(stdin); dicttype = Dict{String,Any}))
    end
    exit(0)
end

for job in JOBS
    simulate(job["study"], job["dir"])
    GC.gc()
end
