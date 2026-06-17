#!/usr/bin/env julia
# coupled_network / switched_transfer -- export entry. julia export.jl [<case-dir>]
# Plots the population of every element vs time (qubit P_e + resonator photon
# number, the latter dashed), with the coupling-switch windows shaded.
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    tlist, expect, labels, kinds, sc, ton, toff = h5open(outfile, "r") do f
        read(f["tlist"]), read(f["expect"]), read(f["labels"]),
        # `kinds` added later; tolerate older results.h5 by assuming all qubits.
        (haskey(f, "kinds") ? read(f["kinds"]) : fill("qubit", length(read(f["labels"])))),
        read(f["sched_coupling"]), read(f["sched_t_on"]), read(f["sched_t_off"])
    end

    fig = Figure(size = (760, 440))
    ax  = Axis(fig[1, 1]; xlabel = "time (ns)", ylabel = "population <n>",
               title = "Switched-coupling transfer")

    # Shade the switch windows (provenance of the protocol).
    palette = [(:gray, 0.12), (:orange, 0.12), (:purple, 0.12)]
    for (k, (c, a, b)) in enumerate(zip(sc, ton, toff))
        vspan!(ax, a, b; color = palette[mod1(k, length(palette))])
        text!(ax, (a + b) / 2, 1.02; text = c, align = (:center, :bottom), fontsize = 11)
    end

    # Every element: qubits as P_e (solid), resonators as photon <n> (dashed).
    for (i, lab) in enumerate(labels)
        is_res = kinds[i] == "resonator"
        lines!(ax, tlist, expect[i, :];
               linewidth = is_res ? 2 : 3,
               linestyle = is_res ? :dash : :solid,
               label = is_res ? "$lab (photon <n>)" : lab)
    end
    # Max-aware top so a resonator photon number >1 isn't clipped and the
    # window labels at y=1.02 still fit.
    ylims!(ax, -0.02, max(1.1, maximum(expect) * 1.05))
    axislegend(ax; position = :rc)

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    outfig = joinpath(outdir, "switched_transfer.png")
    save(outfig, fig)
    println("[done] -> ", outfig)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
