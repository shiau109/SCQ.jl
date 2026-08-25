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

A `[frequency.repeat]` block runs N identical operations and additionally records
the "state after each operation" (`snap_*` datasets: per-op populations and, when
`[collect].states = true`, density matrices). If its `omega` is a
`{ min, max, length }` grid, `main` takes the SWEEP path instead
(`run_tuned_transfer_sweep`), writing `sweep_omega` + `all_snap_expect`
`(n_elements, N, n_omega)`. Legacy explicit-step / sine cases write the same
datasets as before (no `snap_*`).
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    cfg  = load_tuned_dynamics_config(joinpath(case, "device_config.toml"),
                                      joinpath(case, "task_config.toml"))

    # A [frequency.repeat] block with an omega grid (length > 1) selects the sweep path;
    # everything else (scalar omega, explicit steps, sine) is a single run.
    rep      = cfg.frequency.repeat
    is_sweep = rep !== nothing && length(rep.omega_grid) > 1

    outdir = joinpath(case, "output"); mkpath(outdir)
    outfile = joinpath(outdir, "results.h5")

    if is_sweep
        res = run_tuned_transfer_sweep(cfg)
        h5open(outfile, "w") do f
            f["labels"]          = String.(res.labels)
            f["kinds"]           = String.(res.kinds)
            f["freq_labels"]     = String.(res.freq_labels)
            f["sweep_omega"]     = collect(Float64, res.omega_vals)   # swept omega (angular rad/ns)
            f["snap_op"]         = collect(Int, res.op)               # 1..N operation index
            f["snap_t"]          = collect(Float64, res.snap_t)       # snapshot times (ns)
            f["snap_dims"]       = collect(Int, res.dims)
            f["all_snap_expect"] = res.all_snap_expect                # (n_elements, N, n_omega)
            if res.all_snap_states !== nothing
                f["all_snap_states_re"] = real.(res.all_snap_states)  # (D, D, N, n_omega)
                f["all_snap_states_im"] = imag.(res.all_snap_states)
            end
        end
        println("tuned_transfer [sweep]: ", length(res.omega_vals), " omega x ",
                length(res.op), " operations; elements = ", join(res.labels, ", "),
                "  (states ", res.all_snap_states === nothing ? "off" : "on", ")")
        println("[done] -> ", outfile)
        return outfile
    end

    res = run_tuned_transfer(cfg)
    h5open(outfile, "w") do f
        f["tlist"]       = collect(Float64, res.tlist)
        f["expect"]      = res.expect                     # (n_elements, n_times)
        f["labels"]      = String.(res.labels)
        f["kinds"]       = String.(res.kinds)             # "qubit"/"resonator", aligned with labels
        f["freq_labels"] = String.(res.freq_labels)       # qubit names, aligned with freq_traces rows
        f["freq_traces"] = res.freq_traces                # (n_qubits, n_times), angular rad/ns
        f["mode"]        = res.mode                        # "step" | "sine"
        # Step-mode provenance: the frequency schedule windows (all N lowered windows).
        if cfg.frequency.mode == "step"
            f["sched_qubit"] = String[String(w.qubit) for w in cfg.frequency.step]
            f["sched_t_on"]  = Float64[w.t_on  for w in cfg.frequency.step]
            f["sched_t_off"] = Float64[w.t_off for w in cfg.frequency.step]
            f["sched_omega"] = Float64[w.omega for w in cfg.frequency.step]
        end
        # Per-operation snapshots ("state after each operation"); present only when a
        # [frequency.repeat] block defined operations. Additive: legacy files unchanged.
        if res.snap !== nothing
            s = res.snap
            f["snap_op"]     = collect(Int, s.op)          # 1..N operation index
            f["snap_t"]      = collect(Float64, s.t)       # snapshot times (ns)
            f["snap_qubit"]  = String.(s.qubit)
            f["snap_omega"]  = collect(Float64, s.omega)   # tune-to omega per op (angular)
            f["snap_expect"] = s.expect                    # (n_elements, N)
            f["snap_dims"]   = collect(Int, s.dims)
            if s.states !== nothing                        # only when [collect].states = true
                dimH = prod(s.dims); N = length(s.op)
                re = Array{Float64}(undef, dimH, dimH, N); im = similar(re)
                for k in 1:N
                    M = Array(s.states[k].data)
                    re[:, :, k] = real.(M); im[:, :, k] = imag.(M)
                end
                f["snap_states_re"] = re                   # (D, D, N)
                f["snap_states_im"] = im
            end
        end
    end
    println("tuned_transfer [", res.mode, "]: elements = ", join(res.labels, ", "),
            "  (", length(res.tlist), " time steps)")
    for (k, lab) in enumerate(res.labels)
        println("  final <n_$lab> = ", round(res.expect[k, end]; digits = 4))
    end
    if res.snap !== nothing
        println("  operations = ", length(res.snap.op),
                " (states ", res.snap.states === nothing ? "off" : "on", ")")
        for k in 1:length(res.snap.op)
            println("    after op $k (t = $(res.snap.t[k])): ",
                    join([string(res.labels[e], " = ", round(res.snap.expect[e, k]; digits = 4))
                          for e in 1:length(res.labels)], ", "))
        end
    end
    println("[done] -> ", outfile)
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
