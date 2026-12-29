#!/usr/bin/env julia
# studies/cz_gate -- figures: julia export.jl [<case-dir>]
# <case>/output/plots/cz_gate.png: what an experiment would see, and where the gate sits;
# cz_lines.png, when the case asks about its lines: the delay, the gate after another pulse, the counter pulse.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie

function plot_results(case = joinpath(@__DIR__, "example"))
    r, _, a = read_result(joinpath(case, "output", "results.h5"))
    mv(x) = 1e3 .* x
    fig = Figure(size = (1020, 430))
    xl, yl = "$(a["coupler_line"]) pulse (mV)", "$(a["moving_line"]) pulse (mV)"
    ax = Axis(fig[1, 1]; xlabel = xl, ylabel = yl, title = "P11 after a square pulse of $(a["length_ns"]) ns")
    h = heatmap!(ax, mv(r["square_coupler"]), mv(r["square_moving"]), permutedims(r["square_returned"]); colorrange = (0, 1))
    haskey(r, "draws") && scatter!(ax, mv(r["draws"][2, :]), mv(r["draws"][1, :]); color = (:white, 0.6), markersize = 5)
    scatter!(ax, [mv(r["square"][2])], [mv(r["square"][1])]; color = :red, marker = :star5, markersize = 16)
    limits!(ax, extrema(mv(r["square_coupler"])), extrema(mv(r["square_moving"])))
    Colorbar(fig[1, 2], h)
    ax = Axis(fig[1, 3]; xlabel = xl, ylabel = yl, title = "|11> kept, edges of $(a["edge_ns"]) ns; line: phase pi")
    h = heatmap!(ax, mv(r["map_coupler"]), mv(r["map_moving"]), permutedims(r["map_kept"]))
    scatter!(ax, mv(r["line_coupler"]), mv(r["line_moving"]); color = :white, markersize = 5)
    scatter!(ax, [mv(r["gate"][2])], [mv(r["gate"][1])]; color = :red, marker = :star5, markersize = 16)
    Colorbar(fig[1, 4], h)
    outdir = mkpath(joinpath(case, "output", "plots"))
    save(joinpath(outdir, "cz_gate.png"), fig)
    any(k -> haskey(r, k), ("delay", "after_gap", "scan_left")) && save(joinpath(outdir, "cz_lines.png"), plot_lines(r, a))
    println("-> ", outdir)
    return fig
end

"""What the lines do: one panel for each of `[lines] delays`, `[after]` and `[scan]` that was asked."""
function plot_lines(r, a)
    fig = Figure(size = (1180, 380))
    if haskey(r, "delay")
        ax = Axis(fig[1, 1]; xlabel = "coupler pulse later by (ns)", ylabel = "|11> kept, phase pi", title = "both amplitudes tuned again")
        scatterlines!(ax, r["delay"], r["delay_kept"])
    end
    if haskey(r, "after_gap")
        ax = Axis(fig[1, 2]; xlabel = "gap before the gate (ns)", ylabel = "$(a["moving"])'s extra own phase (rad)", title = "after another pulse")
        for (i, l) in enumerate(r["after_first"])
            scatterlines!(ax, r["after_gap"], r["after_own_moving"][i, :]; label = l)
        end
        axislegend(ax)
    end
    if haskey(r, "scan_left")
        ax = Axis(fig[1, 3]; xlabel = "height of the counter pulse / gate pulse", ylabel = "phase a virtual Z cannot take back (rad)",
                  title = "counter pulse behind the gate")
        for (i, l) in enumerate(r["scan_length"])
            scatterlines!(ax, r["scan_ratio"], r["scan_left"][i, :]; label = "$l ns")
        end
        axislegend(ax)
    end
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
