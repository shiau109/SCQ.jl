# The queue. One simulation runs at a time, in a worker process (../worker.jl) that stays alive, so
# that the second run does not load and compile everything again. Cancelling ends that process.
#
# Only this file changes the status of a record:
#
#   queued -> running -> done | failed | cancelled
#   running -> interrupted    the server stopped while it ran
#
# The worker gets one JSON line per simulation on its stdin and answers on its stdout with lines that
# start with MARK; what the study prints goes to log.txt.

const MARK = "@@scq "

mutable struct Runner
    data::String
    threads::Int
    lock::ReentrantLock
    wake::Base.Event
    queue::Vector{String}
    current::Union{Nothing,String}
    cancelled::Bool
    process::Union{Nothing,Base.Process}
    code::Dict{String,Any}                  # what the worker reported about itself
    stamp::UInt64                           # of the code the worker loaded
    closed::Bool
end

Runner(data, threads) = Runner(data, threads, ReentrantLock(), Base.Event(true), String[], nothing, false, nothing,
                               Dict{String,Any}(), UInt64(0), false)

"""Changes when a file of the package or of a study changes, so that a worker with old code is replaced."""
function code_stamp()
    h = UInt64(0)
    for top in ("src", "studies"), (d, _, fs) in walkdir(joinpath(ROOT, top)), f in fs
        endswith(f, ".jl") && (h = hash((f, mtime(joinpath(d, f))), h))
    end
    return h
end

function update!(r::Runner, id, changes)
    dir = joinpath(r.data, id)
    lock(r.lock) do
        isfile(joinpath(dir, RECORD)) || return
        write_record(dir, merge(read_record(dir), Dict{String,Any}(changes)))
    end
    return nothing
end

"""Take up what an earlier server left: queued simulations run, one that was running is marked interrupted."""
function start!(r::Runner)
    for id in simulation_ids(r.data)
        s = read_record(joinpath(r.data, id))["status"]
        s == "queued" && push!(r.queue, id)
        s == "running" && update!(r, id, ["status" => "interrupted", "finished" => _stamp(), "error" => "The server stopped while this was running."])
    end
    Threads.@spawn begin
        worker!(r)                              # so that the first simulation does not wait for the packages
        while !r.closed
            id = lock(() -> isempty(r.queue) ? nothing : (r.cancelled = false; r.current = popfirst!(r.queue)), r.lock)
            if id === nothing
                wait(r.wake)
                continue
            end
            try
                run_one!(r, id)
            catch err
                @error "simulation $id" exception = (err, catch_backtrace())
                update!(r, id, ["status" => "failed", "finished" => _stamp(), "error" => message(err)])
            finally
                lock(() -> r.current = nothing, r.lock)
            end
        end
    end
    return r
end

function enqueue!(r::Runner, id)
    lock(() -> push!(r.queue, id), r.lock)
    notify(r.wake)
    return id
end

function stop_worker!(r::Runner)
    p = r.process
    p === nothing && return
    r.process = nothing
    process_running(p) && kill(p, Base.SIGKILL)
    wait(p)
    return nothing
end

function worker!(r::Runner)
    stamp = code_stamp()
    r.process !== nothing && process_running(r.process) && r.stamp == stamp && return r.process
    stop_worker!(r)
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$ROOT -t $(r.threads),1 $(joinpath(ROOT, "web", "worker.jl"))`
    Sys.islinux() && Sys.which("nice") !== nothing && (cmd = `nice -n 10 $cmd`)       # measurements on the same machine go first
    r.process = open(pipeline(addenv(cmd, "JULIA_LOAD_PATH" => nothing, "JULIA_PROJECT" => nothing); stderr = stderr), "r+")
    r.stamp = stamp
    return r.process
end

function run_one!(r::Runner, id)
    dir = joinpath(r.data, id)
    isfile(joinpath(dir, RECORD)) || return                     # deleted while it waited
    name = read_record(dir)["study"]
    t0 = time()
    update!(r, id, ["status" => "running", "started" => _stamp(), "phase" => "starting"])
    p = worker!(r)
    answer = nothing
    r.cancelled || try
        println(p, JSON.json(Dict("study" => name, "dir" => abspath(dir))))
        while answer === nothing && !eof(p)
            line = readline(p)
            startswith(line, MARK) || continue
            m = JSON.parse(line[length(MARK)+1:end]; dicttype = Dict{String,Any})
            if m["event"] == "phase"
                haskey(m, "code") && (r.code = m["code"])
                update!(r, id, ["phase" => m["phase"], "code" => r.code])
            else
                answer = m
            end
        end
    catch err
        err isa Base.IOError || rethrow()                       # the process is gone; answer stays nothing
    end
    code = nothing
    if answer === nothing
        # Its pipe closes a little before the process ends: wait, or the next simulation is sent to it.
        timedwait(() -> process_exited(p), 10; pollint = 0.05)
        process_exited(p) && (code = p.exitcode)
        stop_worker!(r)
    end
    done = ["finished" => _stamp(), "seconds" => round(time() - t0; digits = 1), "phase" => ""]
    if answer !== nothing
        update!(r, id, [done; "status" => answer["ok"] ? "done" : "failed"; "error" => answer["error"]; "warning" => answer["warning"]])
    elseif r.cancelled
        update!(r, id, [done; "status" => "cancelled"])
    else
        update!(r, id, [done; "status" => "failed";
                        "error" => "The process that computed this ended without an answer (exit code $code); it may have run out of memory."])
    end
    return nothing
end

"""Cancel a queued or running simulation. Returns false when it is neither."""
function cancel!(r::Runner, id)
    state = lock(r.lock) do
        i = findfirst(==(id), r.queue)
        i === nothing || (deleteat!(r.queue, i); return :queued)
        r.current == id || return :none
        r.cancelled = true
        return :running
    end
    state == :queued && update!(r, id, ["status" => "cancelled", "finished" => _stamp()])
    if state == :running
        p = r.process
        p !== nothing && process_running(p) && kill(p, Base.SIGKILL)
    end
    return state != :none
end

function close!(r::Runner)
    r.closed = true
    notify(r.wake)
    p = r.process
    p !== nothing && process_running(p) && kill(p, Base.SIGKILL)
    return nothing
end
