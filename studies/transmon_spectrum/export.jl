#!/usr/bin/env julia
# studies/transmon_spectrum -- export entry. julia export.jl [<case-dir>]
# Spectrum vs the swept variable (ng or Ej/Ec): solid = exact transmon,
# dashed = Duffing approximation, one color per level.
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

# Per-level color palette (same color for a level's exact + Duffing curve).
const LEVEL_COLORS = [:steelblue, :crimson, :seagreen, :darkorange,
                      :purple, :goldenrod, :teal, :sienna]

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    sweep_vals, eigenvalues, eigenvalues_duffing, variable = h5open(outfile, "r") do f
        read(f["sweep_vals"]),
        read(f["eigenvalues"]),
        read(f["eigenvalues_duffing"]),
        read(HDF5.attributes(f)["variable"])
    end

    xlab = variable == "ng" ? "gate charge n_g" : "Ej/Ec"
    nlev = size(eigenvalues, 2)
    fig  = Figure(size = (640, 460))
    ax   = Axis(fig[1, 1]; xlabel = xlab, ylabel = "E_m - E_0 (GHz)",
                title = "Transmon spectrum vs $(variable)  (solid: exact, dashed: Duffing)")
    for k in 1:nlev
        c = LEVEL_COLORS[mod1(k, length(LEVEL_COLORS))]
        lines!(ax, sweep_vals, eigenvalues[:, k];         color = c, linewidth = 1.6)
        lines!(ax, sweep_vals, eigenvalues_duffing[:, k]; color = c,
               linestyle = :dash, linewidth = 1.2)
    end

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    outfig = joinpath(outdir, "transmon_spectrum.png")
    save(outfig, fig)
    println("[done] -> ", outfig)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
