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
        f["omega"]         = collect(Float64, res.omega)
        f["alpha"]         = collect(Float64, res.alpha)
        f["chi_numerical"] = collect(Float64, res.chi_numerical)
        f["lambda"]        = collect(Float64, res.lambda)
        f["idx"]           = collect(Int, res.idx)
        f["overlap"]       = collect(Float64, res.overlap)
        attrs = HDF5.attributes(f)
        attrs["g"]           = res.g
        attrs["chi_perturb"] = res.chi_perturb
        attrs["zz_perturb"]  = res.zz_perturb
        attrs["zz_numerical"] = res.zz_numerical
    end
    println("qq_coupling: g = ", res.g)
    println("  chi  perturb / numerical = ", res.chi_perturb, " / ", res.chi_numerical)
    println("  ZZ   perturb / numerical = ", res.zz_perturb, " / ", res.zz_numerical)
    println("[done] -> ", outfile)
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
