#!/usr/bin/env julia
# studies/transfer -- compute entry: julia run.jl [<case-dir>]   (default: example_gates/)
# Reads <case-dir>/task.toml, writes <case-dir>/output/.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
include(joinpath(@__DIR__, "workflow.jl"))

main(case::AbstractString = joinpath(@__DIR__, "example_gates")) = Transfer.run_case(case)

# The guard lets a warm session `include` this file and call `main(case)` itself.
abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS...)
