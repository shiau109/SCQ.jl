#!/usr/bin/env julia
# driven_r / readout_pulse_shaping -- export entry. julia export.jl [<case-dir>]
# Four-panel figure: V(t), <n>(t), dn/dt, dn/dt vs n.
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    t, n, Vr, Vi, ti, tf = h5open(outfile, "r") do f
        read(f["t"]), read(f["n"]), read(f["V_real"]), read(f["V_imag"]),
        read(HDF5.attributes(f)["ti"]), read(HDF5.attributes(f)["tf"])
    end

    t_us  = t ./ 1e3
    dt    = t[2] - t[1]
    dn    = diff(n) ./ dt
    t_mid = (t[1:end-1] .+ t[2:end]) ./ 2 ./ 1e3
    n_mid = (n[1:end-1] .+ n[2:end]) ./ 2

    fig = Figure(size = (650, 800))
    ax1 = Axis(fig[1, 1]; ylabel = "V(t)")
    lines!(ax1, t_us, Vr; color = :blue, alpha = 0.7, label = "I")
    lines!(ax1, t_us, Vi; color = :red,  alpha = 0.7, label = "Q")
    axislegend(ax1; position = :rb)
    ax2 = Axis(fig[2, 1]; ylabel = "<n>")
    lines!(ax2, t_us, n; color = :blue, alpha = 0.8)
    vlines!(ax2, [ti / 1e3, tf / 1e3]; color = :black, linestyle = :dash)
    ax3 = Axis(fig[3, 1]; xlabel = "t (us)", ylabel = "dn/dt (n/ns)")
    lines!(ax3, t_mid, dn; color = :blue, alpha = 0.8)
    hlines!(ax3, [0.0]; color = :black, linestyle = :dash)
    ax4 = Axis(fig[4, 1]; xlabel = "n", ylabel = "dn/dt (n/ns)")
    lines!(ax4, n_mid, dn; color = :blue, alpha = 0.8)
    hlines!(ax4, [0.0]; color = :black, linestyle = :dash)

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    outfig = joinpath(outdir, "readout_pulse.png")
    save(outfig, fig)
    println("[done] -> ", outfig)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
