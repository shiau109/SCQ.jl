#!/usr/bin/env julia
# coupled_qr / qr_coupling -- compute entry. julia run.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .QRCouplingStudy

"""
    main(case=<example/>) -> outfile

Run the undriven qubit-resonator coupling study on a case directory
(device_config.toml + task_config.toml), writing <case>/output/results.h5.
Re-callable from a warm REPL (see dev/repl.jl).
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    cfg  = load_qr_coupling_config(joinpath(case, "device_config.toml"),
                                   joinpath(case, "task_config.toml"))
    res  = run_qr_coupling(cfg)

    outdir = joinpath(case, "output"); mkpath(outdir)
    outfile = joinpath(outdir, "results.h5")
    h5open(outfile, "w") do f
        f["q_inds"]       = collect(Int, res.q_inds)
        f["E_dressed_q0"] = collect(Float64, res.E_dressed_q0)
        f["E_bare"]       = collect(Float64, res.E_bare)
    end
    println("qr_coupling: dressed |q,0> for q = ", res.q_inds)
    println("[done] -> ", outfile)
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
