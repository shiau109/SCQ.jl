#!/usr/bin/env julia
# coupled_qr / qr_coupling -- compute entry. julia run.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .QRCouplingStudy

case = isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1])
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
