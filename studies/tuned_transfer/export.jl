#!/usr/bin/env julia
# studies/tuned_transfer -- export entry. julia export.jl [<case-dir>]
# Two-panel figure: (top) population of every element vs time (qubit P_e solid,
# resonator photon number dashed); (bottom) each qubit's eigenfrequency omega_i(t)
# in GHz -- the tuning schedule that drives the transfer. A fixed hub qubit shows
# as a flat line; a spoke stepping/oscillating onto it marks a resonance window.
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")
    outdir = joinpath(case, "output", "plots"); mkpath(outdir)

    # A sweep file carries `all_snap_expect`; anything else is a single run.
    is_sweep = h5open(outfile, "r") do f
        haskey(f, "all_snap_expect")
    end
    return is_sweep ? _plot_sweep(outfile, outdir) : _plot_single(outfile, outdir)
end

# Single run: the classic two panels (element populations + qubit frequency schedule),
# plus a third "state after each operation" panel when `snap_*` datasets are present.
function _plot_single(outfile, outdir)
    tlist, expect, labels, kinds, freq_labels, freq_traces, mode =
        h5open(outfile, "r") do f
            read(f["tlist"]), read(f["expect"]), read(f["labels"]),
            # `kinds` added for older results.h5 tolerance; assume qubits if absent.
            (haskey(f, "kinds") ? read(f["kinds"]) : fill("qubit", length(read(f["labels"])))),
            read(f["freq_labels"]), read(f["freq_traces"]), read(f["mode"])
        end
    snap = h5open(outfile, "r") do f
        haskey(f, "snap_op") ?
            (; op = read(f["snap_op"]), t = read(f["snap_t"]),
               expect = read(f["snap_expect"]), omega = read(f["snap_omega"])) : nothing
    end

    fig = Figure(size = (760, snap === nothing ? 620 : 900))
    ax1 = Axis(fig[1, 1]; xlabel = "time (ns)", ylabel = "population <n>",
               title = "Tuned-frequency transfer ($mode)")
    ax2 = Axis(fig[2, 1]; xlabel = "time (ns)", ylabel = "qubit frequency (GHz)")

    # Top: every element -- qubits as P_e (solid), resonators as photon <n> (dashed).
    for (i, lab) in enumerate(labels)
        is_res = kinds[i] == "resonator"
        lines!(ax1, tlist, expect[i, :];
               linewidth = is_res ? 2 : 3,
               linestyle = is_res ? :dash : :solid,
               label = is_res ? "$lab (photon <n>)" : lab)
    end
    # Max-aware top so a resonator photon number > 1 isn't clipped.
    ylims!(ax1, -0.02, max(1.1, maximum(expect) * 1.05))
    # Mark each operation boundary (snapshot time) on the trace.
    snap === nothing || vlines!(ax1, snap.t; color = (:gray, 0.6), linestyle = :dot)
    axislegend(ax1; position = :rc)

    # Middle: qubit frequency trajectories in GHz (angular rad/ns -> /2pi).
    for (k, lab) in enumerate(freq_labels)
        lines!(ax2, tlist, freq_traces[k, :] ./ (2pi); linewidth = 2, label = lab)
    end
    axislegend(ax2; position = :rc)

    # Bottom (repeat only): the state after each operation, vs operation number.
    if snap !== nothing
        om_ghz = round(snap.omega[1] / (2pi); digits = 3)
        ax3 = Axis(fig[3, 1]; xlabel = "operation number", ylabel = "population <n>",
                   title = "state after each operation (omega/2pi = $om_ghz GHz)",
                   xticks = snap.op)
        for (i, lab) in enumerate(labels)
            scatterlines!(ax3, snap.op, snap.expect[i, :]; label = lab)
        end
        axislegend(ax3; position = :rc)
    end

    outfig = joinpath(outdir, "tuned_transfer.png")
    save(outfig, fig)
    println("[done] -> ", outfig)
    return fig
end

# Sweep: per-element heatmaps of the state after each operation over the
# (operation number x omega) grid, plus the final-operation populations vs omega.
function _plot_sweep(outfile, outdir)
    labels, kinds, sweep_omega, snap_op, A =
        h5open(outfile, "r") do f
            read(f["labels"]),
            (haskey(f, "kinds") ? read(f["kinds"]) : fill("qubit", length(read(f["labels"])))),
            read(f["sweep_omega"]), read(f["snap_op"]), read(f["all_snap_expect"])
        end
    om_ghz = sweep_omega ./ (2pi)          # y-axis in GHz
    n_elem = length(labels)
    ncol   = n_elem <= 2 ? 1 : 2

    fig = Figure(size = (460 * ncol + 80, 300 * cld(n_elem, ncol)))
    for i in 1:n_elem
        r = cld(i, ncol)
        c = ((i - 1) % ncol) * 2 + 1
        ax = Axis(fig[r, c]; xlabel = "operation number", ylabel = "omega/2pi (GHz)",
                  title = "$(labels[i]) ($(kinds[i] == "resonator" ? "photon <n>" : "P_e"))",
                  xticks = snap_op)
        hm = heatmap!(ax, snap_op, om_ghz, A[i, :, :]; colormap = :viridis,
                      colorrange = (0, max(1.0, maximum(A))))
        Colorbar(fig[r, c + 1], hm)
    end
    f1 = joinpath(outdir, "tuned_transfer_sweep_heatmaps.png"); save(f1, fig)
    println("[done] -> ", f1)

    fig2 = Figure(size = (640, 400))
    ax2  = Axis(fig2[1, 1]; xlabel = "omega/2pi (GHz)", ylabel = "population <n>",
                title = "population after final operation (op $(snap_op[end])) vs omega")
    for (i, lab) in enumerate(labels)
        lines!(ax2, om_ghz, A[i, end, :]; label = lab)
    end
    axislegend(ax2; position = :rc)
    f2 = joinpath(outdir, "tuned_transfer_sweep_final.png"); save(f2, fig2)
    println("[done] -> ", f2)
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
