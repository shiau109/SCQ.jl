#!/usr/bin/env julia
# isolated_q / transmon -- compute entry (case-directory model). See ../../../CONVENTIONS.md.
#
# Usage:
#   julia studies/isolated_q/transmon/run.jl [<case-dir>]
#
# <case-dir> holds device_config.toml + task_config.toml; results go to
# <case-dir>/output/results.h5. With no argument it runs the bundled example/.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))   # repo root (holds Project.toml)
using SCQ
using HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .TransmonStudy

"""
    main(case=<example/>) -> outfile

Run the transmon study on a case directory (device_config.toml + task_config.toml),
writing <case>/output/results.h5 and returning that path. Re-callable from a warm
REPL (see dev/repl.jl) so the compile cost is paid once, not on every run.
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    device_path = joinpath(case, "device_config.toml")
    task_path   = joinpath(case, "task_config.toml")
    (isfile(device_path) && isfile(task_path)) || error(
        "case dir must contain device_config.toml and task_config.toml: $case")

    cfg = load_eigenstate_config(device_path, task_path)
    res = run_transmon(cfg)

    outdir = joinpath(case, "output"); mkpath(outdir)
    outfile = joinpath(outdir, "results.h5")
    h5open(outfile, "w") do f
        f["lambda_cpb"]   = collect(Float64, res.λ_cpb)
        f["lambda_DO"]    = collect(Float64, res.λ_DO)
        attrs = HDF5.attributes(f)
        attrs["omega_q"]      = res.omega_q
        attrs["alpha"]        = res.alpha
        attrs["n_energy_cut"] = res.n_energy_cut
    end

    println("transmon: omega_q/2pi = ", res.omega_q / 2pi, " GHz, alpha/2pi = ", res.alpha / 2pi, " GHz")
    println("[done] -> ", outfile)
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
