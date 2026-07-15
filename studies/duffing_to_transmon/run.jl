#!/usr/bin/env julia
# studies/duffing_to_transmon -- compute entry. julia run.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .DuffingToTransmonStudy

"""
    main(case=<example/>) -> outfile

Run the Duffing -> transmon characterization on a case directory
(device_config.toml + task_config.toml), writing <case>/output/results.h5.
Re-callable from a warm REPL (see dev/repl.jl).
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    cfg  = load_duffing_to_transmon_config(joinpath(case, "device_config.toml"),
                                           joinpath(case, "task_config.toml"))
    res  = run_duffing_to_transmon(cfg)

    outdir = joinpath(case, "output"); mkpath(outdir)
    outfile = joinpath(outdir, "results.h5")
    h5open(outfile, "w") do f
        # Fitted (Ej, Ec) across the charge-dispersion range ng in [0, 0.5].
        f["ng"] = res.ng
        f["Ej"] = res.Ej
        f["Ec"] = res.Ec
        # Spectra vs level index (relative to E_0): Duffing reference + exact
        # transmon at the charge extremes.
        f["index"]          = res.index
        f["lambda_duffing"] = res.lambda_duffing
        f["lambda_ng0"]     = res.lambda_ng0
        f["lambda_ng5"]     = res.lambda_ng5
        attrs = HDF5.attributes(f)
        attrs["omega"]  = res.omega
        attrs["alpha"]  = res.alpha
        attrs["Ej_ng0"] = res.EjEc_ng0[1]
        attrs["Ec_ng0"] = res.EjEc_ng0[2]
        attrs["Ej_ng5"] = res.EjEc_ng5[1]
        attrs["Ec_ng5"] = res.EjEc_ng5[2]
    end
    println("duffing_to_transmon: ng=0 -> Ej=$(res.EjEc_ng0[1]), Ec=$(res.EjEc_ng0[2]); ",
            "ng=0.5 -> Ej=$(res.EjEc_ng5[1]), Ec=$(res.EjEc_ng5[2])")
    println("[done] -> ", outfile)
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
