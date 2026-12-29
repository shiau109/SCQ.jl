#!/usr/bin/env julia
# studies/idle_points -- figures: julia export.jl [<case-dir>]
# <case>/output/plots/idle_points.png: the cost with one qubit held at each candidate, and what the best sets are made of.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie

function plot_results(case = joinpath(@__DIR__, "example"))
    r, _, _ = read_result(joinpath(case, "output", "results.h5"))
    q = r["qubits"]
    fig = Figure(size = (1080, 420))
    ticks = [m * 10.0^k for k in -5:2 for m in (1, 2, 5)]
    ax = Axis(fig[1, 1]; xlabel = "idle f01 (GHz)", ylabel = "error added to a layer (%)", yscale = log10, yticks = (ticks, string.(round.(ticks; sigdigits = 1))),
              title = "one qubit held there, the others at their best")
    for (i, e) in enumerate(q)
        haskey(r, "held_$(e)_f01") || continue
        y = r["held_$(e)_total"]
        ok = isfinite.(y)
        any(ok) && scatterlines!(ax, r["held_$(e)_f01"][ok], 100 .* y[ok]; label = e, color = Makie.wong_colors()[mod1(i, 7)])
    end
    axislegend(ax)
    n = length(r["set"])
    ax = Axis(fig[1, 2]; xticks = (1:n, r["set"]), ylabel = "error added to a layer (%)", title = "on which qubit")
    stack = [i for i in eachindex(q), _ in 1:n]
    x = [s for _ in eachindex(q), s in 1:n]
    barplot!(ax, vec(x), 100 .* vec(r["error"]); stack = vec(stack), color = [Makie.wong_colors()[mod1(i, 7)] for i in vec(stack)], gap = 0.4)
    Legend(fig[1, 3], [PolyElement(color = Makie.wong_colors()[mod1(i, 7)]) for i in eachindex(q)], q)
    outdir = mkpath(joinpath(case, "output", "plots"))
    save(joinpath(outdir, "idle_points.png"), fig)
    println("-> ", outdir)
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
