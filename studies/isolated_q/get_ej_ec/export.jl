#!/usr/bin/env julia
# isolated_q / get_ej_ec -- export entry. julia export.jl [<case-dir>]
# Plots fitted Ej, Ec vs n_g from <case>/output/results.h5.
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    ng, Ej, Ec = h5open(outfile, "r") do f
        read(f["ng"]), read(f["Ej"]), read(f["Ec"])
    end

    fig = Figure(size = (820, 360))
    ax1 = Axis(fig[1, 1]; xlabel = "n_g", ylabel = "Ej (GHz)", title = "Fitted Ej vs n_g")
    lines!(ax1, ng, Ej; color = :blue)
    ax2 = Axis(fig[1, 2]; xlabel = "n_g", ylabel = "Ec (GHz)", title = "Fitted Ec vs n_g")
    lines!(ax2, ng, Ec; color = :red)

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    outfig = joinpath(outdir, "fitted_EjEc_vs_ng.png")
    save(outfig, fig)
    println("[done] -> ", outfig)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
