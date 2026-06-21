#!/usr/bin/env julia
# Warm dev session -- start once, then iterate without paying compile each run.
#
#   julia -i dev/repl.jl
#
# Then in the live REPL:
#   includet("studies/isolated_q/transmon_spectrum/run.jl")   # `using Revise` makes this hot-reload
#   main()                                            # first call compiles
#   main("D:/cases/my_case")                          # later calls = just the sim
#
# Editing TOML configs needs NO Revise (configs are re-read on every main() call);
# Revise is only for editing Julia code (src/ or a study's workflow.jl), which it
# hot-reloads in-place so you never restart this session.
#
# Requires Revise in your default (global) env -- it is a dev tool, NOT a project
# dependency:  julia -e 'using Pkg; Pkg.activate(); Pkg.add("Revise")'

import Pkg
Pkg.activate(dirname(@__DIR__))     # repo root (holds Project.toml)

try
    @eval using Revise              # MUST precede `using SCQ` so src/ edits hot-reload
catch
    @warn "Revise not found in your default env; src/ edits will NOT hot-reload. " *
          "Install once with: julia -e 'using Pkg; Pkg.activate(); Pkg.add(\"Revise\")'"
end

using SCQ
@info "SCQ warm session ready -- includet a study's run.jl, then call main(case)"
