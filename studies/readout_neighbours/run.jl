#!/usr/bin/env julia
# studies/readout_neighbours -- compute entry: julia run.jl [<case-dir>]   (default: example/)
# Reads <case-dir>/task.toml, writes <case-dir>/output/.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
include(joinpath(@__DIR__, "workflow.jl"))

main(case::AbstractString = joinpath(@__DIR__, "example")) = ReadoutNeighbours.run_case(case)

# The guard lets a warm session `include` this file and call `main(case)` itself.
abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS...)
