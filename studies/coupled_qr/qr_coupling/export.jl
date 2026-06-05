#!/usr/bin/env julia
# coupled_qr / qr_coupling -- export entry. julia export.jl [<case-dir>]
# Plots bare transmon vs dressed |q,0> energies.
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    q_inds, E_dressed, E_bare = h5open(outfile, "r") do f
        read(f["q_inds"]), read(f["E_dressed_q0"]), read(f["E_bare"])
    end

    fig = Figure(size = (640, 420))
    ax  = Axis(fig[1, 1]; xlabel = "transmon level q",
               ylabel = "Energy (GHz, rel. ground)",
               title = "Bare transmon vs dressed |q,0>")
    scatter!(ax, 0:length(E_bare)-1, E_bare; label = "bare transmon", color = :steelblue, markersize = 9)
    scatter!(ax, q_inds, E_dressed; label = "dressed |q,0>", color = :crimson, markersize = 9)
    axislegend(ax; position = :lt)

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    outfig = joinpath(outdir, "bare_vs_dressed.png")
    save(outfig, fig)
    println("[done] -> ", outfig)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
