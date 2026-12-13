#!/usr/bin/env julia
# studies/transfer -- figures: julia export.jl [<case-dir>]
# A sweep of modulate.freq also gives <case>/output/ds_sim.h5: the same quantity a parametric-drive
# experiment measures, so scqat's parametric_drive_decoherence estimator can analyse it.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie, HDF5

"""The observables worth a line: with many levels, the ones that are ever populated."""
shown(r) = [i for i in axes(r["expect"], 1) if length(r["labels"]) <= 6 || maximum(r["expect"][i, :, :]) > 0.05]

function plot_single(r, outdir)
    fig = Figure(size = (760, 620))
    ax = Axis(fig[1, 1]; ylabel = r["kind"], title = join(r["elements"], ", "))
    for i in shown(r)
        lines!(ax, r["t"], r["expect"][i, :]; label = r["labels"][i])
    end
    haskey(r, "saved_t") && vlines!(ax, r["saved_t"]; color = (:gray, 0.6), linestyle = :dot)
    axislegend(ax; position = :rc)
    ax2 = Axis(fig[2, 1]; xlabel = "time (ns)", ylabel = "bare f01 (GHz)")
    for (i, e) in enumerate(get(r, "moving", String[]))
        lines!(ax2, r["f01_t"], r["f01"][i, :]; label = e)
    end
    haskey(r, "moving") ? axislegend(ax2; position = :rc) : hidedecorations!(ax2)
    linkxaxes!(ax, ax2)
    rowsize!(fig.layout, 2, Relative(haskey(r, "moving") ? 0.35 : 0.02))
    save(joinpath(outdir, "transfer.png"), fig)
    return fig
end

function plot_sweep(r, outdir, parameter)
    key = haskey(r, "saved_expect") ? "saved_expect" : "expect"
    x, xlabel = key == "expect" ? (r["t"], "time (ns)") : (collect(1:length(r["saved_t"])), "operation")
    rows = shown(r)
    fig = Figure(size = (420 * min(2, length(rows)) + 60, 300 * cld(length(rows), 2)))
    for (n, i) in enumerate(rows)
        a, b = cld(n, 2), 2 * mod1(n, 2) - 1
        ax = Axis(fig[a, b]; xlabel, ylabel = parameter, title = r["labels"][i])
        hm = heatmap!(ax, x, r["sweep"], r[key][i, :, :]; colorrange = (0, 1))
        Colorbar(fig[a, b+1], hm)
    end
    save(joinpath(outdir, "sweep.png"), fig)
    return fig
end

"""Population of the first excited element against (modulation frequency, time), as scqat reads it."""
function export_virtual(r, case, element)
    k = findfirst(==(element), r["elements"])
    p = dropdims(sum(r["expect"][[i for (i, l) in enumerate(r["labels"]) if l[k] == '1'], :, :]; dims = 1); dims = 1)
    path = joinpath(case, "output", "ds_sim.h5")
    h5open(path, "w") do f
        f["rho_11"] = permutedims(p)
        f["driving_frequency"] = 1e9 .* r["sweep"]           # Hz, the modulation frequency
        f["driving_time"] = r["t"]                           # ns
        HDF5.attributes(f)["source"] = "SCQ.jl studies/transfer (virtual experiment)"
    end
    println("-> ", path)
end

function plot_results(case = joinpath(@__DIR__, "example_gates"))
    r, _, a = read_result(joinpath(case, "output", "results.h5"))
    r["kind"] = a["observe"] == "elements" ? "level number" : "population"
    outdir = mkpath(joinpath(case, "output", "plots"))
    fig = haskey(r, "sweep") ? plot_sweep(r, outdir, a["sweep_parameter"]) : plot_single(r, outdir)
    get(a, "sweep_parameter", "") == "modulate.freq" && a["observe"] == "levels" &&
        export_virtual(r, case, first(r["moving"]))
    println("-> ", outdir)
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
