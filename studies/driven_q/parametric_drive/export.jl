#!/usr/bin/env julia
# driven_q / parametric_drive -- export entry. julia export.jl [<case-dir>]
# Single run -> state populations vs time. Sweep -> |e,0> population heatmap.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

case    = isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1])
outfile = joinpath(case, "output", "results.h5")
isfile(outfile) || error("missing results (run run.jl first): $outfile")

labels = ["|e,0>", "|g,0>", "|e,1>", "|g,1>"]
cols   = [:royalblue, :crimson, :seagreen, :darkorange]
outdir = joinpath(case, "output", "plots"); mkpath(outdir)

h5open(outfile, "r") do f
    tlist = read(f["tlist"])
    mode  = read(HDF5.attributes(f)["mode"])
    if mode == "single"
        E = read(f["expect"])                      # (n_states, n_times)
        fig = Figure(size = (640, 400))
        ax  = Axis(fig[1, 1]; xlabel = "time (ns)", ylabel = "population",
                   title = "Parametric drive: state populations")
        for s in 1:size(E, 1)
            lines!(ax, tlist, E[s, :]; label = labels[s], color = cols[s])
        end
        axislegend(ax; position = :rt)
        save(joinpath(outdir, "populations.png"), fig)
        println("[done] -> ", joinpath(outdir, "populations.png"))
    else
        A  = read(f["all_expect"])                 # (n_states, n_times, n_sweep)
        sv = read(f["sweep_vals"])
        fig = Figure(size = (700, 460))
        ax  = Axis(fig[1, 1]; xlabel = "time (ns)", ylabel = "sweep value (rad/ns)",
                   title = "|e,0> population vs (time, sweep)")
        hm = heatmap!(ax, tlist, sv, A[1, :, :]; colormap = :viridis)
        Colorbar(fig[1, 2], hm, label = "P(|e,0>)")
        save(joinpath(outdir, "population_heatmap.png"), fig)
        println("[done] -> ", joinpath(outdir, "population_heatmap.png"))
    end
end
