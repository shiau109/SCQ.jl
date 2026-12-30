#!/usr/bin/env julia
# studies/readout_neighbours -- figures: julia export.jl [<case-dir>]
# <case>/output/plots/readout_neighbours.png: the phase flip of every neighbour; with [scan], what a lower step at both ends of the
# pulse does to it, and to the signal of the qubit that is read.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie

function plot_results(case = joinpath(@__DIR__, "example"))
    r, _, a = read_result(joinpath(case, "output", "results.h5"))
    scan = haskey(r, "scan_flip")
    fig = Figure(size = (scan ? 1180 : 460, 340))
    pc(x) = 100 .* x
    names = r["neighbour"]
    echoed = a["x180_ns"] != "Float64[]"
    flip = pc(echoed ? r["flip_x180"] : r["flip"])
    ax = Axis(fig[1, 1]; ylabel = "phase flip (%)", title = "reading $(a["read"])" * (echoed ? ", neighbours echoed" : ""), xticks = (eachindex(names), names), xgridvisible = false)
    barplot!(ax, eachindex(names), flip; gap = 0.5, bar_labels = [string(round(x; digits = 2)) for x in flip], label_size = 12)
    ylims!(ax, 0, 1.2 * max(maximum(flip), 1e-3))
    if scan
        F = r["scan_flip"]
        j = argmin(vec(minimum(maximum(F; dims = 1); dims = 2)))
        ax = Axis(fig[1, 2]; xlabel = "step at either end (ns)", ylabel = "phase flip (%)", title = "step at $(round(r["scan_ratio"][j]; digits = 2)) of the plateau")
        foreach(n -> scatterlines!(ax, r["scan_step"], pc(F[n, :, j]); label = names[n]), eachindex(names))
        Legend(fig[1, 3], ax)
        ax = Axis(fig[1, 4]; xlabel = "step at either end (ns)", ylabel = "signal, against no step", title = "what it costs the readout of $(a["read"])")
        scatterlines!(ax, r["scan_step"], r["scan_signal"][:, j]; color = :black)
    end
    path = joinpath(mkpath(joinpath(case, "output", "plots")), "readout_neighbours.png")
    save(path, fig)
    println("-> ", path)
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
