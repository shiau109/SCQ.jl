#!/usr/bin/env julia
# isolated_q / ng_sweep -- compute entry. julia run.jl [<case-dir>]
# Case dir holds device_config.toml + task_config.toml; results -> <case>/output/results.h5.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .NgSweepStudy

case = isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1])
cfg  = load_eigenstate_config(joinpath(case, "device_config.toml"),
                              joinpath(case, "task_config.toml"))
res  = run_ng_sweep(cfg)

outdir = joinpath(case, "output"); mkpath(outdir)
outfile = joinpath(outdir, "results.h5")
h5open(outfile, "w") do f
    f["ng"]          = res.ng
    f["eigenvalues"] = res.eigenvalues          # (n_ng, n_levels)
end
println("ng_sweep: ", length(res.ng), " points x ", size(res.eigenvalues, 2), " levels")
println("[done] -> ", outfile)
