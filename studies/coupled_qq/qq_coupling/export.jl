#!/usr/bin/env julia
# coupled_qq / qq_coupling -- export entry. julia export.jl [<case-dir>]
# Two panels (chi, ZZ in MHz) vs qubit-qubit detuning Delta: perturbative curve
# vs numerical. A single nominal point (length-1 sweep) renders as one marker.
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    delta, chi_p, zz_p, chi1_num, zz_num, g = h5open(outfile, "r") do f
        read(f["delta"]),
        read(f["chi_perturb"]),
        read(f["zz_perturb"]),
        read(f["chi1_numerical"]),
        read(f["zz_numerical"]),
        read(HDF5.attributes(f)["g"])
    end

    MHz = 1e3   # GHz -> MHz for readability
    dM  = delta .* MHz

    println("qq_coupling summary (g = $g GHz, $(length(delta)) point(s)):")
    if length(delta) == 1
        println("  Delta = $(delta[1]) GHz")
        println("  chi:  perturb = $(chi_p[1]*MHz) MHz   numerical = $(chi1_num[1]*MHz) MHz")
        println("  ZZ:   perturb = $(zz_p[1]*MHz) MHz   numerical = $(zz_num[1]*MHz) MHz")
    else
        println("  Delta in [$(first(delta)), $(last(delta))] GHz")
    end

    # Robust y-limits from the numerical curve: the perturbative formula diverges
    # near Delta = 0, alpha2, -alpha1, so it must not set the scale.
    function ylims_from(num)
        finite = filter(isfinite, num) .* MHz
        isempty(finite) && return nothing
        lo, hi = minimum(finite), maximum(finite)
        pad = max(0.1 * (hi - lo), 1.0)
        return (lo - pad, hi + pad)
    end

    single = length(delta) == 1
    plotpts!(ax, x, y; kw...) = single ? scatter!(ax, x, y; kw...) : lines!(ax, x, y; kw...)

    fig = Figure(size = (920, 420))

    ax_chi = Axis(fig[1, 1]; xlabel = "detuning Delta = w1 - w2 (MHz)",
                  ylabel = "chi (MHz)", title = "cross-Kerr chi")
    plotpts!(ax_chi, dM, chi_p .* MHz;   color = :steelblue, label = "perturbative")
    plotpts!(ax_chi, dM, chi1_num .* MHz; color = :crimson,  label = "numerical (q1)")
    let yl = ylims_from(chi1_num); yl === nothing || ylims!(ax_chi, yl...) end
    axislegend(ax_chi; position = :rt)

    ax_zz = Axis(fig[1, 2]; xlabel = "detuning Delta = w1 - w2 (MHz)",
                 ylabel = "ZZ (MHz)", title = "ZZ shift")
    plotpts!(ax_zz, dM, zz_p .* MHz;  color = :steelblue, label = "perturbative")
    plotpts!(ax_zz, dM, zz_num .* MHz; color = :crimson,  label = "numerical")
    let yl = ylims_from(zz_num); yl === nothing || ylims!(ax_zz, yl...) end
    axislegend(ax_zz; position = :rt)

    Label(fig[0, :], "QQ coupling vs detuning (g = $(g*MHz) MHz)";
          fontsize = 16, font = :bold)

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    outfig = joinpath(outdir, "qq_coupling.png")
    save(outfig, fig)
    println("[done] -> ", outfig)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
