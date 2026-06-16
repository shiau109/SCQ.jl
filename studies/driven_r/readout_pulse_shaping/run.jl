#!/usr/bin/env julia
# driven_r / readout_pulse_shaping -- compute entry. julia run.jl [<case-dir>]
# Case dir holds device_config.toml + task_config.toml; results -> <case>/output/results.h5.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .ReadoutStudy

"""
    main(case=<example/>) -> outfile

Run the readout pulse-shaping study on a case directory
(device_config.toml + task_config.toml), writing <case>/output/results.h5.
Re-callable from a warm REPL (see dev/repl.jl).
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    cfg  = load_readout_config(joinpath(case, "device_config.toml"),
                               joinpath(case, "task_config.toml"))
    L = run_readout(cfg)

    outdir = joinpath(case, "output"); mkpath(outdir)
    outfile = joinpath(outdir, "results.h5")
    h5open(outfile, "w") do f
        f["t"]      = collect(Float64, L.t)
        f["n"]      = collect(Float64, L.n)
        f["V_real"] = real.(L.pulse_timeamp)
        f["V_imag"] = imag.(L.pulse_timeamp)
        a = HDF5.attributes(f)
        a["ti"] = L.ti; a["tf"] = L.tf
    end
    println("readout: max <n> = ", round(maximum(L.n), digits = 3), ", <n>(end) = ", round(L.n[end], digits = 4))
    println("[done] -> ", outfile)
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
