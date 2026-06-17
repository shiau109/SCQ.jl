#!/usr/bin/env julia
# coupled_qq / qq_coupling -- export entry. julia export.jl [<case-dir>]
# Bar chart comparing perturbative vs numerical chi and ZZ (in MHz).
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    chi_num, chi_p, zz_p, zz_num, g = h5open(outfile, "r") do f
        read(f["chi_numerical"]),
        read(HDF5.attributes(f)["chi_perturb"]),
        read(HDF5.attributes(f)["zz_perturb"]),
        read(HDF5.attributes(f)["zz_numerical"]),
        read(HDF5.attributes(f)["g"])
    end

    MHz = 1e3   # GHz -> MHz for readability
    perturb   = [chi_p, zz_p] .* MHz
    numerical = [chi_num[1], zz_num] .* MHz

    println("qq_coupling summary (g = $g GHz):")
    println("  chi:  perturb = $(perturb[1]) MHz   numerical = $(numerical[1]) MHz")
    println("  ZZ:   perturb = $(perturb[2]) MHz   numerical = $(numerical[2]) MHz")

    fig = Figure(size = (560, 420))
    ax  = Axis(fig[1, 1]; ylabel = "shift (MHz)",
               title = "QQ coupling: perturbative vs numerical",
               xticks = ([1, 2], ["chi", "ZZ"]))
    barplot!(ax, [0.8, 1.8], perturb;   width = 0.35, color = :steelblue, label = "perturbative")
    barplot!(ax, [1.2, 2.2], numerical; width = 0.35, color = :crimson,   label = "numerical")
    axislegend(ax; position = :rt)

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    outfig = joinpath(outdir, "qq_coupling.png")
    save(outfig, fig)
    println("[done] -> ", outfig)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
