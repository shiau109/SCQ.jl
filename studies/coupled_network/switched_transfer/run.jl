#!/usr/bin/env julia
# coupled_network / switched_transfer -- compute entry. julia run.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .SwitchedTransferStudy

"""
    main(case=<example/>) -> outfile

Run the open-system switched-coupling transfer study on a case directory
(device_config.toml + task_config.toml), writing <case>/output/results.h5.
Re-callable from a warm REPL (see dev/repl.jl).
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    cfg  = load_coupled_dynamics_config(joinpath(case, "device_config.toml"),
                                        joinpath(case, "task_config.toml"))
    res  = run_switched_transfer(cfg)

    outdir = joinpath(case, "output"); mkpath(outdir)
    outfile = joinpath(outdir, "results.h5")
    h5open(outfile, "w") do f
        f["tlist"]  = collect(Float64, res.tlist)
        f["expect"] = res.expect                       # (n_elements, n_times)
        f["labels"] = String.(res.labels)
        f["kinds"]  = String.(res.kinds)               # "qubit"/"resonator", aligned with labels
        f["sched_coupling"] = String[w.coupling for w in res.windows]
        f["sched_t_on"]     = Float64[w.t_on  for w in res.windows]
        f["sched_t_off"]    = Float64[w.t_off for w in res.windows]
    end
    println("switched_transfer: elements = ", join(res.labels, ", "),
            "  (", length(res.tlist), " time steps)")
    for (k, lab) in enumerate(res.labels)
        println("  final <n_$lab> = ", round(res.expect[k, end]; digits = 4))
    end
    println("[done] -> ", outfile)
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
