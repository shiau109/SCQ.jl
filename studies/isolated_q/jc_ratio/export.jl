#!/usr/bin/env julia
# isolated_q / jc_ratio -- export entry. julia export.jl [<case-dir>]
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    d = h5open(outfile, "r") do f
        (ratio = read(f["ratio"]),
         w01_exact = read(f["w01_exact"]),   w01_approx = read(f["w01_approx"]),
         a_exact   = read(f["alpha_exact"]), a_approx   = read(f["alpha_approx"]))
    end

    fig = Figure(size = (900, 380))
    ax1 = Axis(fig[1, 1]; xlabel = "Ej/Ec", ylabel = "omega_01 (rad/ns)", title = "Frequency")
    lines!(ax1, d.ratio, d.w01_approx; color = :orange, linestyle = :dash, label = "Duffing")
    lines!(ax1, d.ratio, d.w01_exact;  color = :red, label = "exact")
    axislegend(ax1; position = :rb)
    ax2 = Axis(fig[1, 2]; xlabel = "Ej/Ec", ylabel = "anharmonicity (rad/ns)", title = "Anharmonicity")
    lines!(ax2, d.ratio, d.a_approx; color = :orange, linestyle = :dash, label = "Duffing")
    lines!(ax2, d.ratio, d.a_exact;  color = :red, label = "exact")
    axislegend(ax2; position = :rb)

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    outfig = joinpath(outdir, "freq_anharmonicity_vs_EjEc.png")
    save(outfig, fig)
    println("[done] -> ", outfig)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
