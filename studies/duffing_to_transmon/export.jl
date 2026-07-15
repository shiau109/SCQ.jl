#!/usr/bin/env julia
# studies/duffing_to_transmon -- export entry. julia export.jl [<case-dir>]
# Three figures from results.h5: fitted Ej/Ec vs ng, Duffing-vs-exact level
# spectra, and the per-level deviation from the Duffing reference.
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    d = h5open(outfile, "r") do f
        a = HDF5.attributes(f)
        (; ng = read(f["ng"]), Ej = read(f["Ej"]), Ec = read(f["Ec"]),
           index          = read(f["index"]),
           lambda_duffing = read(f["lambda_duffing"]),
           lambda_ng0     = read(f["lambda_ng0"]),
           lambda_ng5     = read(f["lambda_ng5"]),
           omega = read(a["omega"]), alpha = read(a["alpha"]))
    end

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)

    # Fig 1: fitted Ej, Ec vs gate charge ng.
    fig1 = Figure(size = (560, 420))
    ax1  = Axis(fig1[1, 1]; xlabel = "gate charge n_g", ylabel = "energy (GHz)",
                title = "Fitted transmon Ej, Ec vs n_g  (omega=$(d.omega), alpha=$(d.alpha))")
    lines!(ax1, d.ng, d.Ej; color = :steelblue, label = "Ej")
    lines!(ax1, d.ng, d.Ec; color = :crimson,   label = "Ec")
    axislegend(ax1; position = :rc)
    f1 = joinpath(outdir, "ej_ec_vs_ng.png"); save(f1, fig1)

    # Fig 2: spectrum vs level index -- Duffing model vs exact transmon (ng=0, 0.5).
    fig2 = Figure(size = (560, 440))
    ax2  = Axis(fig2[1, 1]; xlabel = "level index", ylabel = "E_m - E_0 (GHz)",
                title = "Spectrum: Duffing model vs exact transmon")
    scatterlines!(ax2, d.index, d.lambda_duffing; color = :black,     label = "Duffing model")
    scatterlines!(ax2, d.index, d.lambda_ng0;     color = :steelblue, label = "transmon ng=0")
    scatterlines!(ax2, d.index, d.lambda_ng5;     color = :crimson,   label = "transmon ng=0.5")
    axislegend(ax2; position = :lt)
    f2 = joinpath(outdir, "levels_duffing_vs_transmon.png"); save(f2, fig2)

    # Fig 3: deviation from the Duffing reference (zero line).
    fig3 = Figure(size = (560, 440))
    ax3  = Axis(fig3[1, 1]; xlabel = "level index", ylabel = "E_transmon - E_Duffing (GHz)",
                title = "Deviation from Duffing model (reference)")
    hlines!(ax3, [0.0]; color = :black, linestyle = :dash)
    scatterlines!(ax3, d.index, d.lambda_ng0 .- d.lambda_duffing; color = :steelblue, label = "ng=0")
    scatterlines!(ax3, d.index, d.lambda_ng5 .- d.lambda_duffing; color = :crimson,   label = "ng=0.5")
    axislegend(ax3; position = :lt)
    f3 = joinpath(outdir, "levels_difference.png"); save(f3, fig3)

    println("[done] -> ", outdir)
    return outdir
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
