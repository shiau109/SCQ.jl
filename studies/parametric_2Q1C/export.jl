#!/usr/bin/env julia
# studies/parametric_2Q1C -- export entry. julia export.jl [<case-dir>]
# Single run -> key-state populations + all-states heatmap.
# Sweep -> transfer heatmaps + final-time populations vs sweep value.
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")
    outdir = joinpath(case, "output", "plots"); mkpath(outdir)

    h5open(outfile, "r") do f
        tlist  = read(f["tlist"])
        labels = read(f["labels"])
        mode   = read(HDF5.attributes(f)["mode"])
        sidx(l) = findfirst(==(l), labels)
        key  = ["|000>", "|100>", "|010>", "|001>"]
        cols = [:gray, :royalblue, :crimson, :seagreen]
        # Leakage = any element occupying level 2 or higher.
        leak = [k for (k, l) in enumerate(labels) if occursin(r"[2-9]", l)]

        if mode == "single"
            P = read(f["populations"])                     # (n_states, n_times)
            fig = Figure(size = (720, 420))
            ax  = Axis(fig[1, 1]; xlabel = "time (ns)", ylabel = "population",
                       title = "Parametric 2Q1C: key basis states |q1 q2 c>")
            for (l, c) in zip(key, cols)
                lines!(ax, tlist, P[sidx(l), :]; label = l, color = c, linewidth = 2)
            end
            isempty(leak) || lines!(ax, tlist, vec(sum(P[leak, :]; dims = 1));
                                    label = "leakage (level >= 2)",
                                    color = :black, linestyle = :dash)
            axislegend(ax; position = :rc)
            f1 = joinpath(outdir, "key_states.png"); save(f1, fig)
            println("[done] -> ", f1)

            fig2 = Figure(size = (760, 640))
            ax2  = Axis(fig2[1, 1]; xlabel = "time (ns)", ylabel = "basis state",
                        yticks = (1:length(labels), labels), yticklabelsize = 9,
                        title = "All basis-state populations")
            hm = heatmap!(ax2, tlist, 1:length(labels), permutedims(P);
                          colormap = :viridis)
            Colorbar(fig2[1, 2], hm, label = "population")
            f2 = joinpath(outdir, "all_states_heatmap.png"); save(f2, fig2)
            println("[done] -> ", f2)
        else
            A  = read(f["all_populations"])                # (n_states, n_times, n_sweep)
            sv = read(f["sweep_vals"])
            sweep_param = read(HDF5.attributes(f)["sweep_param"])

            fig = Figure(size = (720, 720))
            for (row, l) in enumerate(("|010>", "|100>"))  # transfer target first
                ax = Axis(fig[row, 1]; xlabel = "time (ns)",
                          ylabel = "$sweep_param (GHz)",
                          title = "P($l) vs (time, $sweep_param)")
                hm = heatmap!(ax, tlist, sv, A[sidx(l), :, :];
                              colormap = :viridis, colorrange = (0, 1))
                Colorbar(fig[row, 2], hm)
            end
            f1 = joinpath(outdir, "sweep_heatmaps.png"); save(f1, fig)
            println("[done] -> ", f1)

            fig2 = Figure(size = (640, 400))
            ax2  = Axis(fig2[1, 1]; xlabel = "$sweep_param (GHz)",
                        ylabel = "final population",
                        title = "Final-time populations vs $sweep_param")
            for (l, c) in zip(key, cols)
                lines!(ax2, sv, A[sidx(l), end, :]; label = l, color = c)
            end
            isempty(leak) || lines!(ax2, sv, vec(sum(A[leak, end, :]; dims = 1));
                                    label = "leakage", color = :black,
                                    linestyle = :dash)
            axislegend(ax2; position = :rc)
            f2 = joinpath(outdir, "final_vs_sweep.png"); save(f2, fig2)
            println("[done] -> ", f2)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
