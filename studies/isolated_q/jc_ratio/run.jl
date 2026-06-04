#!/usr/bin/env julia
# isolated_q / jc_ratio -- compute entry. julia run.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .JCRatioStudy

case = isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1])
cfg  = load_eigenstate_config(joinpath(case, "device_config.toml"),
                              joinpath(case, "task_config.toml"))
res  = run_jc_ratio(cfg)

outdir = joinpath(case, "output"); mkpath(outdir)
outfile = joinpath(outdir, "results.h5")
h5open(outfile, "w") do f
    f["ratio"]        = res.ratio
    f["w01_exact"]    = res.w01_exact
    f["alpha_exact"]  = res.alpha_exact
    f["w01_approx"]   = res.w01_approx
    f["alpha_approx"] = res.alpha_approx
end
println("jc_ratio: ", length(res.ratio), " ratios swept")
println("[done] -> ", outfile)
