#!/usr/bin/env julia
# isolated_q / jc_ratio -- compute entry. julia run.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .JCRatioStudy

"""
    main(case=<example/>) -> outfile

Run the Ej/Ec-ratio sweep on a case directory (device_config.toml + task_config.toml),
writing <case>/output/results.h5. Re-callable from a warm REPL (see dev/repl.jl).
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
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
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
