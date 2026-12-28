#!/usr/bin/env julia
# studies/cz_gate -- figures: julia export.jl [<case-dir>]
# <case>/output/plots/cz_gate.png: what an experiment would see, and where the gate sits.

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
    println("-> ", outdir)
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
