#!/usr/bin/env julia
# isolated_q / ng_sweep -- export entry. julia export.jl [<case-dir>]
# Reads <case>/output/results.h5 and plots energy levels vs n_g.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

case    = isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1])
outfile = joinpath(case, "output", "results.h5")
isfile(outfile) || error("missing results (run run.jl first): $outfile")

ng, E = h5open(outfile, "r") do f
    read(f["ng"]), read(f["eigenvalues"])      # E: (n_ng, n_levels)
end

fig = Figure(size = (520, 420))
ax  = Axis(fig[1, 1]; xlabel = "gate charge n_g", ylabel = "E_m - E_0 (rad/ns)",
           title = "Transmon charge dispersion")
for k in 1:size(E, 2)
    lines!(ax, ng, E[:, k] .- E[:, 1]; linewidth = 1.5)
end

outdir = joinpath(case, "output", "plots"); mkpath(outdir)
outfig = joinpath(outdir, "charge_dispersion.png")
save(outfig, fig)
println("[done] -> ", outfig)
