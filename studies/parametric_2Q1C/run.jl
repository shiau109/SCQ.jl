#!/usr/bin/env julia
# studies/parametric_2Q1C -- compute entry. julia run.jl [<case-dir>]
# Case dir holds device_config.toml + task_config.toml; results -> <case>/output/results.h5.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .Parametric2Q1CStudy

"""
    main(case=<example/>) -> outfile

Run the parametric 2Q1C transfer study on a case directory (device_config.toml
+ task_config.toml), writing <case>/output/results.h5 (basis-state populations,
single run or sweep). Re-callable from a warm REPL (see dev/repl.jl).
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    cfg  = load_parametric_2q1c_config(joinpath(case, "device_config.toml"),
                                       joinpath(case, "task_config.toml"))
    res  = run_parametric_2q1c(cfg)

    outdir = joinpath(case, "output"); mkpath(outdir)
    outfile = joinpath(outdir, "results.h5")
    h5open(outfile, "w") do f
        f["tlist"]  = collect(Float64, res.tlist)
        f["labels"] = String.(res.labels)      # "|n1 n2 nc>", tensor order (q1, q2, c)
        attrs = HDF5.attributes(f)
        attrs["mode"]    = String(res.mode)
        attrs["q1_name"] = String(cfg.q1.name)
        attrs["q2_name"] = String(cfg.q2.name)
        attrs["c_name"]  = String(cfg.c.name)
        attrs["dims"]    = Int[cfg.dims.q1, cfg.dims.q2, cfg.dims.c]
        if res.mode == :single
            f["populations"] = res.populations             # (n_states, n_times)
        else
            f["all_populations"] = res.all_populations     # (n_states, n_times, n_sweep)
            f["sweep_vals"]      = collect(Float64, res.sweep_vals)   # GHz
            attrs["sweep_param"] = res.sweep_param
        end
    end
    println("parametric_2q1c: mode = ", res.mode, ", ", length(res.tlist),
            " time steps, dims = ", [cfg.dims.q1, cfg.dims.q2, cfg.dims.c])
    if res.mode == :single
        i(l) = findfirst(==(l), res.labels)
        P = res.populations
        println("  total population (t_end) = ", round(sum(P[:, end]); digits = 10))
        println("  final: P(|100>) = ", round(P[i("|100>"), end]; digits = 4),
                "  P(|010>) = ",       round(P[i("|010>"), end]; digits = 4),
                "  P(|001>) = ",       round(P[i("|001>"), end]; digits = 4))
    end
    println("[done] -> ", outfile)
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
