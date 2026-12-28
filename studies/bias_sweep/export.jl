#!/usr/bin/env julia
# studies/bias_sweep -- figures: julia export.jl [<case-dir>]
# <case>/output/plots/bias_sweep.png: one panel per observable.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie

function plot_results(case = joinpath(@__DIR__, "example"))
    r, u, a = read_result(joinpath(case, "output", "results.h5"))
    n = length(r["questions"])
    fig = Figure(size = (720, 90 + 210n))
    for i in 1:n
        # small quantities in MHz
        y, unit = r["values"][i, :], r["units"][i]
        small = unit == "GHz" && maximum(abs, filter(isfinite, y); init = 0.0) < 0.5
        ax = Axis(fig[i, 1]; ylabel = "$(r["questions"][i]) ($(small ? "MHz" : unit))",
                  xlabel = i == n ? "$(a["swept"])$(isempty(u["x"]) ? "" : " ($(u["x"]))")" : "")
        lines!(ax, r["x"], small ? 1e3 .* y : y)
        i < n && hidexdecorations!(ax; grid = false)
    end
    path = joinpath(mkpath(joinpath(case, "output", "plots")), "bias_sweep.png")
    save(path, fig)
    println("-> ", path)
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
