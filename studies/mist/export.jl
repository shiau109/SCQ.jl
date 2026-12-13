#!/usr/bin/env julia
# studies/mist -- figures: julia export.jl [<case-dir>]
# List mode: populations and photon number of every point. Grid mode: map of the surviving
# population. plot_mist.ipynb looks at one result in more detail.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie
include(joinpath(@__DIR__, "storage.jl"))
using .MISTStorage

function plot_point(dir)
    r = read_populations(joinpath(dir, "populations.h5"))
    out = mkpath(joinpath(dir, "plots"))
    L = level_of(r.point)
    title = "ng = $(round(r.point.ng; digits = 4)), $L = $(round(getproperty(r.point, L); sigdigits = 4))"
    for ref in keys(r.pops[1])
        fig = Figure(size = (760, 900))
        for s in 1:2
            ax = Axis(fig[s, 1]; ylabel = "population", title = "from |$(s - 1)>, reference $ref, $title")
            for m in axes(r.pops[s][ref], 2)
                lines!(ax, r.times, r.pops[s][ref][:, m]; label = "$(m - 1)")
            end
            Legend(fig[s, 2], ax, "mode")
        end
        ax = Axis(fig[3, 1]; xlabel = "time (ns)", ylabel = "photon number")
        foreach(s -> lines!(ax, r.times, r.n_bar[s]; label = "|$(s - 1)>"), 1:2)
        Legend(fig[3, 2], ax, "qubit")
        save(joinpath(out, "populations_$ref.png"), fig)
    end
    println("-> ", out)
end

function plot_grid(path)
    r = read_summary(path)
    out = mkpath(joinpath(dirname(dirname(path)), "plots"))
    for ref in keys(r.pops[1])
        fig = Figure(size = (1000, 420))
        for s in 1:2
            ax = Axis(fig[1, 2s-1]; xlabel = "ng", ylabel = r.level == :eps ? "drive rate (GHz)" : "photon number",
                      title = "|$(s - 1)> still in its mode at the end ($ref)")
            hm = heatmap!(ax, r.ng, r.level_axis, r.pops[s][ref][:, :, end, s]; colorrange = (0, 1))
            Colorbar(fig[1, 2s], hm)
        end
        save(joinpath(out, "survival_$ref.png"), fig)
    end
    println("-> ", out)
end

function plot_results(case = joinpath(@__DIR__, "example"))
    out = joinpath(case, "output")
    grid, list = joinpath(out, "grid", "populations", "summary.h5"), joinpath(out, "list")
    isfile(grid) && plot_grid(grid)
    isdir(list) && foreach(plot_point, filter(d -> isfile(joinpath(d, "populations.h5")), readdir(list; join = true)))
    isfile(grid) || isdir(list) || throw(ArgumentError("no results under $out (run run.jl first)"))
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
