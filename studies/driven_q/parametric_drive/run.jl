#!/usr/bin/env julia
# driven_q / parametric_drive -- compute entry. julia run.jl [<case-dir>]
# Case dir holds device_config.toml + task_config.toml; results -> <case>/output/results.h5.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .ParametricStudy

case = isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1])
cfg  = load_parametric_config(joinpath(case, "device_config.toml"),
                              joinpath(case, "task_config.toml"))
res  = run_parametric(cfg)

outdir = joinpath(case, "output"); mkpath(outdir)
outfile = joinpath(outdir, "results.h5")
h5open(outfile, "w") do f
    f["tlist"] = collect(Float64, res.tlist)
    HDF5.attributes(f)["mode"] = String(res.mode)
    if res.mode == :single
        f["expect"] = res.expect                       # (n_states, n_times)
    else
        f["all_expect"] = res.all_expect               # (n_states, n_times, n_sweep)
        f["sweep_vals"] = collect(Float64, res.sweep_vals)
        HDF5.attributes(f)["sweep_param"] = res.sweep_param
    end
end
println("parametric_drive: mode = ", res.mode, ", ", length(res.tlist), " time steps")
println("[done] -> ", outfile)
