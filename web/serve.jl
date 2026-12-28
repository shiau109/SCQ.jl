#!/usr/bin/env julia
# The web page: julia web/serve.jl [<config.toml>]      (default: web/config.toml, else the defaults)
# See web/README.md.

import Pkg
Pkg.activate(@__DIR__; io = devnull)
using SCQWeb

function main(path = joinpath(@__DIR__, "config.toml"))
    given = !isempty(ARGS)
    given && !isfile(path) && error("no such file: $path")
    s = serve(isfile(path) ? read_config(path) : Config())
    try
        wait(s)
    catch err
        err isa InterruptException || rethrow()
    finally
        close(s)
    end
end

abspath(PROGRAM_FILE) == @__FILE__() && (Base.exit_on_sigint(false); main(ARGS...))
