#!/usr/bin/env julia
# coupled_qq / qq_coupling -- compute entry. julia run.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .QQCouplingStudy

"""
    main(case=<example/>) -> outfile

Run the undriven qubit-qubit (ZZ) coupling study on a case directory
(device_config.toml + task_config.toml), writing <case>/output/results.h5.
Re-callable from a warm REPL (see dev/repl.jl).
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    cfg  = load_qq_coupling_config(joinpath(case, "device_config.toml"),
                                   joinpath(case, "task_config.toml"))
    res  = run_qq_coupling(cfg)

    outdir = joinpath(case, "output"); mkpath(outdir)
    outfile = joinpath(outdir, "results.h5")
    h5open(outfile, "w") do f
        # Per-detuning arrays (length n; n = 1 for a single nominal point).
        f["delta"]          = collect(Float64, res.delta)
        f["omega1"]         = collect(Float64, res.omega1)
        f["chi_perturb"]    = collect(Float64, res.chi_perturb)
        f["zz_perturb"]     = collect(Float64, res.zz_perturb)
        f["chi1_numerical"] = collect(Float64, res.chi1_numerical)
        f["chi2_numerical"] = collect(Float64, res.chi2_numerical)
        f["zz_numerical"]   = collect(Float64, res.zz_numerical)
        f["overlap"]        = collect(Float64, res.overlap)
        # Fixed scalars.
        attrs = HDF5.attributes(f)
        attrs["g"]      = res.g
        attrs["omega2"] = res.omega2
        attrs["alpha1"] = res.alpha1
        attrs["alpha2"] = res.alpha2
    end
    println("qq_coupling: g = ", res.g, ", ", length(res.delta), " detuning point(s)")
    println("  Delta range = [", first(res.delta), ", ", last(res.delta), "] GHz")
    println("[done] -> ", outfile)
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
