#!/usr/bin/env julia
# studies/transmon_spectrum -- compute entry. julia run.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .TransmonSpectrumStudy

"""
    main(case=<example/>) -> outfile

Run the transmon eigen-spectrum sweep on a case directory (device_config.toml +
task_config.toml), writing <case>/output/results.h5.
Re-callable from a warm REPL (see dev/repl.jl).
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    cfg  = load_transmon_spectrum_config(joinpath(case, "device_config.toml"),
                                         joinpath(case, "task_config.toml"))
    res  = run_transmon_spectrum(cfg)

    outdir = joinpath(case, "output"); mkpath(outdir)
    outfile = joinpath(outdir, "results.h5")
    h5open(outfile, "w") do f
        # Sweep axis (length n) and spectra (n x n_levels), relative to E_0.
        f["sweep_vals"]          = res.sweep_vals
        f["eigenvalues"]         = res.eigenvalues
        f["eigenvalues_duffing"] = res.eigenvalues_duffing
        attrs = HDF5.attributes(f)
        attrs["variable"] = res.variable   # "ng" | "ej_ec_ratio"
    end
    println("transmon_spectrum: ", length(res.sweep_vals), " points x ",
            size(res.eigenvalues, 2), " levels (", res.variable, ")")
    println("[done] -> ", outfile)
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
