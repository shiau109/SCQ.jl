#!/usr/bin/env julia
# studies/tuned_transfer -- export entry. julia export.jl [<case-dir>]
# Two-panel figure: (top) population of every element vs time (qubit P_e solid,
# resonator photon number dashed); (bottom) each qubit's eigenfrequency omega_i(t)
# in GHz -- the tuning schedule that drives the transfer. A fixed hub qubit shows
# as a flat line; a spoke stepping/oscillating onto it marks a resonance window.
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    tlist, expect, labels, kinds, freq_labels, freq_traces, mode =
        h5open(outfile, "r") do f
            read(f["tlist"]), read(f["expect"]), read(f["labels"]),
            # `kinds` added for older results.h5 tolerance; assume qubits if absent.
            (haskey(f, "kinds") ? read(f["kinds"]) : fill("qubit", length(read(f["labels"])))),
            read(f["freq_labels"]), read(f["freq_traces"]), read(f["mode"])
        end

    fig = Figure(size = (760, 620))
    ax1 = Axis(fig[1, 1]; xlabel = "time (ns)", ylabel = "population <n>",
               title = "Tuned-frequency transfer ($mode)")
    ax2 = Axis(fig[2, 1]; xlabel = "time (ns)", ylabel = "qubit frequency (GHz)")

    # Top: every element -- qubits as P_e (solid), resonators as photon <n> (dashed).
    for (i, lab) in enumerate(labels)
        is_res = kinds[i] == "resonator"
        lines!(ax1, tlist, expect[i, :];
               linewidth = is_res ? 2 : 3,
               linestyle = is_res ? :dash : :solid,
               label = is_res ? "$lab (photon <n>)" : lab)
    end
    # Max-aware top so a resonator photon number > 1 isn't clipped.
    ylims!(ax1, -0.02, max(1.1, maximum(expect) * 1.05))
    axislegend(ax1; position = :rc)

    # Bottom: qubit frequency trajectories in GHz (angular rad/ns -> /2pi).
    for (k, lab) in enumerate(freq_labels)
        lines!(ax2, tlist, freq_traces[k, :] ./ (2pi); linewidth = 2, label = lab)
    end
    axislegend(ax2; position = :rc)

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    outfig = joinpath(outdir, "tuned_transfer.png")
    save(outfig, fig)
    println("[done] -> ", outfig)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
