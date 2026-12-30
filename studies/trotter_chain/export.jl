#!/usr/bin/env julia
# studies/trotter_chain -- figures: julia export.jl [<case-dir>]
# Reads <case-dir>/output/results.h5, writes <case-dir>/output/plots/.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie

const AXIS = Dict("swap.ratio" => "(theta_first / theta_second)^2", "reset.freq" => "tone (GHz)",
                  "reset.flux_amp" => "tone amplitude (Phi0)", "reset.after" => "wait after the reset (ns)")
const SHOWN = (("w_s", "slow weight w_s"), ("source_from_sink", "source with only the sink excited"),
               ("left_relay", "left in the relay by one reset"))

"""The populations of the sink and of the source, step by step, at the first point of a sweep."""
function plot_chain!(fig, r)
    P, e = r["population"][:, :, :, 1], r["elements"]
    N = 0:size(P, 1)-1
    ax = Axis(fig[1, 1]; xlabel = "step", ylabel = "population above the empty chain", yscale = log10,
              title = "sink $(e[3])", limits = (nothing, (1e-4, 1.5)))
    for (p, l) in ((1, "both"), (2, "sink only"), (3, "source only"))
        lines!(ax, N, max.(P[:, 3, p] .- P[:, 3, 4], 1e-6); label = l)
    end
    axislegend(ax; position = :lb)
    ax = Axis(fig[1, 2]; xlabel = "step", ylabel = "population above the empty chain", title = "source $(e[1]), only $(e[3]) excited")
    lines!(ax, N, P[:, 1, 2] .- P[:, 1, 4])
end

function plot_results(case = joinpath(@__DIR__, "example"))
    r, _, a = read_result(joinpath(case, "output", "results.h5"))
    outdir = mkpath(joinpath(case, "output", "plots"))
    two = haskey(r, "sweep2")
    fig = Figure(size = (1080, haskey(r, "sweep1") ? 700 : 380))
    top = fig[1, 1] = GridLayout()
    plot_chain!(top, r)
    if haskey(r, "sweep1")
        g = fig[2, 1] = GridLayout()
        for (i, (k, name)) in enumerate(SHOWN)
            if two
                ax = Axis(g[1, 2i-1]; title = name, xlabel = AXIS[a["sweep1_parameter"]], ylabel = AXIS[a["sweep2_parameter"]])
                hm = heatmap!(ax, r["sweep1"], r["sweep2"], r[k]; colorrange = (0, min(1, maximum(r[k]))))
                Colorbar(g[1, 2i], hm)
            else
                scatterlines!(Axis(g[1, i]; ylabel = name, xlabel = AXIS[a["sweep1_parameter"]]), r["sweep1"], r[k])
            end
        end
    end
    save(joinpath(outdir, "trotter_chain.png"), fig)
    println("-> ", outdir)
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
