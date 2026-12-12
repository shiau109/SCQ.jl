#!/usr/bin/env julia
# A session that stays warm, so that a run costs only its computation.
#
#   julia -i -t auto dev/repl.jl
#   julia> include("studies/transfer/run.jl"); main("path/to/case")
#
# With Revise installed in the global environment, edits in src/ take effect at once.
# A task.toml is read anew by every run.

import Pkg
Pkg.activate(dirname(@__DIR__))

try
    @eval using Revise
catch
    @warn "Revise is not installed in the global environment; edits in src/ need a restart"
end

using SCQ
