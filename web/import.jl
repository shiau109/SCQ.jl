#!/usr/bin/env julia
# Copy a case that was run from the command line, with its results, into the simulations of the page:
#
#   julia web/import.jl <case-dir> [--title "..."] [--note "..."] [--study <name>] [--config <config.toml>]
#
# The case itself is not changed. A running server shows it at the next refresh.

import Pkg
Pkg.activate(@__DIR__; io = devnull)
using SCQWeb

function main(args...)
    opt, cases, i = Dict{String,String}(), String[], 1
    while i <= length(args)
        if startswith(args[i], "--")
            key = args[i][3:end]
            key in ("title", "note", "study", "config") || error("unknown option --$key")
            i < length(args) || error("--$key needs a value")
            opt[key] = args[i+1]
            i += 2
        else
            push!(cases, args[i])
            i += 1
        end
    end
    isempty(cases) && error("give the case directories to import")
    path = get(opt, "config", joinpath(@__DIR__, "config.toml"))
    haskey(opt, "config") && !isfile(path) && error("no such file: $path")
    cfg = isfile(path) ? read_config(path) : Config()
    for c in cases
        id = try
            import_case(cfg.data, c; study = get(opt, "study", nothing), title = get(opt, "title", ""), note = get(opt, "note", ""))
        catch err
            err isa ArgumentError || rethrow()
            println(stderr, c, " was not imported: ", err.msg)
            exit(1)
        end
        println(c, " -> ", joinpath(cfg.data, id))
    end
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS...)
