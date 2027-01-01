#!/usr/bin/env julia
# studies/readout_limit -- figures: julia export.jl [<case-dir>]
# <case>/output/plots/readout_limit.png: how often the readout moves the qubit, against power and offset charge, for both states;
# and against power alone, at the worst offset charge and averaged over them.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie

function plot_results(case = joinpath(@__DIR__, "example"))
    r, _, a = read_result(joinpath(case, "output", "results.h5"))
    n, pc = r["photons"], x -> 100 .* x
    fig = Figure(size = (1180, 360))
    for s in 1:2
        ax = Axis(fig[1, s]; xlabel = "photons (steady, qubit in 0)", ylabel = s == 1 ? "offset charge" : "", title = "$(a["read"]) in $(s - 1)")
        top = max(1, maximum(pc(r["lost"])))
        h = heatmap!(ax, n, r["ng"], pc(r["lost"][:, :, s]); colorrange = (0, top), colormap = :Blues)
        r["limit"][s] > 0 && vlines!(ax, r["limit"][s]; color = :black, linestyle = :dash)
        s == 2 && Colorbar(fig[1, 3], h; label = "moved by the readout (%)")
    end
    ax = Axis(fig[1, 4]; xlabel = "photons (steady, qubit in 0)", ylabel = "moved by the readout (%)", yscale = log10, title = "solid: worst offset charge, dashed: averaged")
    floor_ = 1e-3
    for s in 1:2
        lines!(ax, n, max.(pc(r["worst"][:, s]), floor_); label = "qubit in $(s - 1)", color = Cycled(s))
        lines!(ax, n, max.(pc(r["average"][:, s]), floor_); linestyle = :dash, color = Cycled(s))
    end
    hlines!(ax, pc(a["allowed"]); color = :gray, linestyle = :dot)
    axislegend(ax; position = :rb)
    ylims!(ax, floor_, 150)
    path = joinpath(mkpath(joinpath(case, "output", "plots")), "readout_limit.png")
    save(path, fig)
    println("-> ", path)
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
