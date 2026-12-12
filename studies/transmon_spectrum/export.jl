#!/usr/bin/env julia
# studies/transmon_spectrum -- figures: julia export.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie

function plot_results(case = joinpath(@__DIR__, "example"))
    r, _, a = read_result(joinpath(case, "output", "results.h5"))
    fig = Figure(size = (640, 460))
    ax = Axis(fig[1, 1]; xlabel = a["variable"] == "ng" ? "gate charge ng" : "Ej/Ec", ylabel = "E_m - E_0 (GHz)",
              title = "$(a["element"]): solid exact, dashed Duffing")
    for m in axes(r["levels"], 1)
        lines!(ax, r["x"], r["levels"][m, :]; color = Cycled(m))
        lines!(ax, r["x"], r["levels_duffing"][m, :]; color = Cycled(m), linestyle = :dash)
    end
    path = joinpath(mkpath(joinpath(case, "output", "plots")), "transmon_spectrum.png")
    save(path, fig)
    println("-> ", path)
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
