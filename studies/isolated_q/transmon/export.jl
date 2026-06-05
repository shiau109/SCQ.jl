#!/usr/bin/env julia
# isolated_q / transmon -- export entry (figures from output). See ../../../CONVENTIONS.md.
#
# Usage:
#   julia studies/isolated_q/transmon/export.jl [<case-dir>]
#
# Reads <case-dir>/output/results.h5 (written by run.jl) and saves the
# charge-basis vs Duffing energy-level comparison. Plotting + HDF5 only.
#
# Structured as `plot_results(case)` so a warm Julia session (REPL / AgentREPL
# MCP) can hot-reload edits via Revise and just re-call it -- no restart, no
# CairoMakie reload. The script-guard keeps `julia export.jl` working as before.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))   # repo root (holds Project.toml)
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    λ_cpb, λ_DO = h5open(outfile, "r") do f
        read(f["lambda_cpb"]), read(f["lambda_DO"])
    end

    n     = min(length(λ_cpb), length(λ_DO))
    idx   = 0:(n - 1)
    E_cpb = (λ_cpb[1:n] .- λ_cpb[1])
    E_DO  = (λ_DO[1:n]  .- λ_DO[1])

    fig = Figure(size = (600, 600))
    ax  = Axis(fig[1, 1]; ylabel = "Energy (rad/ns)",
               title = "Transmon levels: charge basis vs Duffing",
               xticklabelsvisible = false)
    scatter!(ax, idx, E_cpb; label = "Charge basis (CPB)", color = :blue, markersize = 9)
    scatter!(ax, idx, E_DO;  label = "Duffing oscillator", color = :red, marker = :rect, markersize = 9)
    axislegend(ax; position = :lt)

    ax2 = Axis(fig[2, 1]; xlabel = "Level index", ylabel = "|E_DO - E_CPB| (log)",
               yscale = log10, title = "Duffing - charge basis difference")
    linkxaxes!(ax, ax2)
    scatter!(ax2, idx[2:end], max.(abs.(E_DO .- E_cpb)[2:end], 1e-12); color = :green, markersize = 9)

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    outfig = joinpath(outdir, "transmon_levels_cpb_vs_duffing.png")
    save(outfig, fig)
    println("[done] -> ", outfig)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
