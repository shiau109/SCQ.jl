#!/usr/bin/env julia
# studies/qr_coupling -- figures: julia export.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie

function plot_results(case = joinpath(@__DIR__, "example"))
    r, _, a = read_result(joinpath(case, "output", "results.h5"))
    fig = Figure(size = (1000, 420))
    ax = Axis(fig[1, 1]; xlabel = "transmon level q", ylabel = "dressed - bare (MHz)", title = "shift of |q, 0>")
    scatterlines!(ax, r["level"], 1e3 .* (r["dressed"][:, 1] .- r["bare"]))
    ax = Axis(fig[1, 2]; xlabel = "photon number n", ylabel = "f_r(q, n -> n+1) - f_bare (MHz)", title = "resonator frequency")
    for q in 1:min(3, length(r["level"]))
        scatterlines!(ax, r["photons"][1:end-1], 1e3 .* (r["resonator_step"][q, :] .- a["f_bare"]); label = "q = $(q - 1)")
    end
    axislegend(ax)
    path = joinpath(mkpath(joinpath(case, "output", "plots")), "qr_coupling.png")
    save(path, fig)
    println("-> ", path)
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
