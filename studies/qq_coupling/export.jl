#!/usr/bin/env julia
# studies/qq_coupling -- figures: julia export.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie

function plot_results(case = joinpath(@__DIR__, "example"))
    r, _, a = read_result(joinpath(case, "output", "results.h5"))
    x = r["f01_a"] .- r["f01_b"]
    fig = Figure(size = (640, 460))
    ax = Axis(fig[1, 1]; xlabel = "f01($(a["a"])) - f01($(a["b"])) (GHz)", ylabel = "ZZ (MHz)")
    scatterlines!(ax, x, 1e3 .* r["zz"]; label = "dressed levels")
    lines!(ax, x, 1e3 .* r["zz_perturbative"]; linestyle = :dash, color = :black, label = "second order")
    ok = filter(isfinite, r["zz"])
    isempty(ok) || ylims!(ax, 1e3 * minimum(ok) - 1, 1e3 * maximum(ok) + 1)   # the formula diverges
    axislegend(ax)
    path = joinpath(mkpath(joinpath(case, "output", "plots")), "zz.png")
    save(path, fig)
    println("-> ", path)
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
