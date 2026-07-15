#!/usr/bin/env julia
# studies/tuned_transfer -- compute entry. julia run.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .TunedTransferStudy

"""
    main(case=<example/>) -> outfile

Run the open-system tuned-frequency transfer study on a case directory
(device_config.toml + task_config.toml), writing <case>/output/results.h5.
Constant couplings + time-dependent qubit eigenfrequencies (inverse of
switched_transfer). Re-callable from a warm REPL (see dev/repl.jl).
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    cfg  = load_tuned_dynamics_config(joinpath(case, "device_config.toml"),
                                      joinpath(case, "task_config.toml"))
    res  = run_tuned_transfer(cfg)

    outdir = joinpath(case, "output"); mkpath(outdir)
    outfile = joinpath(outdir, "results.h5")
    h5open(outfile, "w") do f
        f["tlist"]       = collect(Float64, res.tlist)
        f["expect"]      = res.expect                     # (n_elements, n_times)
        f["labels"]      = String.(res.labels)
        f["kinds"]       = String.(res.kinds)             # "qubit"/"resonator", aligned with labels
        f["freq_labels"] = String.(res.freq_labels)       # qubit names, aligned with freq_traces rows
        f["freq_traces"] = res.freq_traces                # (n_qubits, n_times), angular rad/ns
        f["mode"]        = res.mode                        # "step" | "sine"
        # Step-mode provenance: the frequency schedule windows.
        if cfg.frequency.mode == "step"
            f["sched_qubit"] = String[String(w.qubit) for w in cfg.frequency.step]
            f["sched_t_on"]  = Float64[w.t_on  for w in cfg.frequency.step]
            f["sched_t_off"] = Float64[w.t_off for w in cfg.frequency.step]
            f["sched_omega"] = Float64[w.omega for w in cfg.frequency.step]
        end
    end
    println("tuned_transfer [", res.mode, "]: elements = ", join(res.labels, ", "),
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
