#!/usr/bin/env julia
# studies/floquet_hybridization -- export entry. julia export.jl [<case-dir>]
#
# Branches on the Ej/Ec axis length, because a full 2D sweep would otherwise
# emit hundreds of unreadable line plots:
#
#   length 1 (single Ej/Ec) -- line figures per (n_g, reference):
#     1. floquet_spectrum_*    tracked quasienergies vs drive amp (fan chart)
#     2. hybridization_*       Theta_0 (black, |0> vs not-|0>) and Theta_1
#                              (red, |1> vs not-|1>) vs drive amp -- the
#                              fixed-frequency 1D cut of arXiv:2501.09161
#                              FIG. S9(a); colors match the paper.
#     3. hybridization_stark_* the same, on Eq. S37's power axis.
#
#   length > 1 -- heatmaps per (n_g, reference, computational state):
#     map_theta_*              Theta over (Ej/Ec, zeta), the FIG. S9 format.
#
# NOTE: the heatmap's power axis is the raw drive amplitude zeta, NOT
# delta_omega/omega_q. Eq. S37 has (omega_d^2 - omega_q^2)^2 in the
# denominator, and omega_q grows with Ej, so the Stark ratio diverges as the
# sweep approaches omega_d == omega_q and cannot serve as a shared axis.
#
# `plot_results(case)` + script-guard: re-callable in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

# Theta can be numerically 0 (overlap 1.0); clamp for the log axis.
const THETA_FLOOR = 1e-12

# FIG. S9 of arXiv:2501.09161 spans omega/omega_q = 1.2 .. 1.8. With Ec and
# omega_d fixed that maps to a band in Ej/Ec, marked on the maps for reference.
function _paper_band(omega_d, Ec)
    # omega_d/omega_q = t  =>  omega_q = omega_d/t = sqrt(8 r Ec^2) - Ec
    ratio_for(t) = ((omega_d / t / Ec + 1)^2) / 8
    return (ratio_for(1.8), ratio_for(1.2))   # (low, high) in Ej/Ec
end

function _plot_spectrum(amp, quasi, n_g, ref, omega_d, outfig)
    n_modes = size(quasi, 2)
    fig = Figure(size = (700, 460))
    ax  = Axis(fig[1, 1];
               title  = "Floquet quasienergies | n_g=$(n_g), ref=$(ref), " *
                        "omega_d=$(round(omega_d; sigdigits = 6)) GHz",
               xlabel = "charge drive amp zeta (GHz)",
               ylabel = "quasienergy (GHz)")
    for k in 1:n_modes
        lines!(ax, amp, quasi[:, k]; linewidth = 1.2,
               label = k <= 8 ? "mode $(k-1)" : nothing)
    end
    axislegend(ax; position = :rt, nbanks = 2, labelsize = 9)
    save(outfig, fig)
    println("  saved ", outfig)
end

function _plot_hybridization(x, theta, n_g, ref, xlabel, outfig)
    fig = Figure(size = (700, 400))
    ax  = Axis(fig[1, 1];
               title  = "Hybridization Theta = 1 - |<c|psi>|^2 | n_g=$(n_g), ref=$(ref)",
               xlabel = xlabel,
               ylabel = "Theta", yscale = log10)
    th0 = max.(theta[:, 1], THETA_FLOOR)
    th1 = max.(theta[:, 2], THETA_FLOOR)
    lines!(ax, x, th0; color = :black, linewidth = 1.8, label = "|0> vs not |0>")
    lines!(ax, x, th1; color = :red,   linewidth = 1.8, label = "|1> vs not |1>")
    hlines!(ax, [0.5]; color = :gray, linestyle = :dash, linewidth = 1.0)
    ylims!(ax, THETA_FLOOR / 2, 1.0)
    axislegend(ax; position = :lt)
    save(outfig, fig)
    println("  saved ", outfig)
end

# Theta over (Ej/Ec, zeta) -- the FIG. S9 format. log10 colour scale because
# Theta spans a ~1e-5 off-resonance baseline to ~0.5 on resonance; a linear
# scale renders the whole map flat.
function _plot_theta_map(ratios, amp, theta_map, n_g, ref, state,
                         omega_d, Ec, ratio_to_wdwq, outfig)
    # Drop the zeta = 0 row: Theta is identically 0 there by construction (the
    # reference state IS the undriven mode), so it only wastes colour range.
    a0    = length(amp) > 1 ? 2 : 1
    ampv  = amp[a0:end]
    z     = log10.(max.(theta_map[:, a0:end], THETA_FLOOR))
    hi    = maximum(z)
    lo    = max(minimum(z), hi - 5)       # clip 5 decades below the peak

    fig = Figure(size = (900, 540))
    Label(fig[0, 1:2],
          "Theta(|$(state)> vs not |$(state)>)   |   n_g=$(n_g), ref=$(ref)";
          fontsize = 15, font = :bold)
    ax = Axis(fig[1, 1]; xlabel = "Ej/Ec",
              ylabel = "charge drive amp zeta (GHz)")
    hm = heatmap!(ax, ratios, ampv, z; colormap = :magma, colorrange = (lo, hi))
    Colorbar(fig[1, 2], hm, label = "log10 Theta")

    # Mark FIG. S9's omega/omega_q = 1.2 .. 1.8 window. Labelled via the legend
    # rather than floating text, which collides with the data at some scales.
    band_lo, band_hi = _paper_band(omega_d, Ec)
    vlines!(ax, [band_lo, band_hi]; color = (:cyan, 0.9), linestyle = :dash,
            linewidth = 1.5, label = "FIG. S9 window (omega/omega_q 1.2-1.8)")
    axislegend(ax; position = :lt, labelsize = 9, framevisible = true)

    # Second axis (top): qubit frequency omega_q (GHz), with the FIG. S9
    # omega_d/omega_q ratio on a second tick-label line. Both are monotonic
    # functions of Ej/Ec at fixed Ec, so they share the bottom axis's ticks.
    # Title lives in the Label above so it cannot collide with these ticks.
    omega_q_of(r) = sqrt(8 * r * Ec * Ec) - Ec
    ticks = range(first(ratios), last(ratios); length = 6)
    ticklabels = [string(round(omega_q_of(t); digits = 2), "\n(",
                         round(ratio_to_wdwq(t); digits = 2), ")") for t in ticks]
    ax2 = Axis(fig[1, 1]; xaxisposition = :top,
               xlabel = "omega_q (GHz)   [omega_d / omega_q]",
               xticks = (collect(ticks), ticklabels))
    hidespines!(ax2); hideydecorations!(ax2)
    linkxaxes!(ax, ax2)
    xlims!(ax, first(ratios), last(ratios))

    # Fixed parameters that set the sweep, printed on the (dark) lower-left
    # corner of the map where no resonance features fall.
    text!(ax, first(ratios) + 0.5, ampv[1] + 0.02 * (ampv[end] - ampv[1]);
          text = "Ec = $(round(Ec; sigdigits = 4)) GHz\n" *
                 "omega_d = $(round(omega_d; sigdigits = 6)) GHz",
          align = (:left, :bottom), color = :white, fontsize = 11)

    save(outfig, fig)
    println("  saved ", outfig)
end

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    h5open(outfile, "r") do f
        amp      = read(f["amp_grid"])
        ngs      = read(f["n_g_axis"])
        ratios   = read(f["ej_ec_ratio_axis"])
        omega_d  = read(HDF5.attributes(f)["omega_d"])
        refs     = split(read(HDF5.attributes(f)["references"]), ",")
        n_points = read(HDF5.attributes(f)["n_points"])

        # Index the point groups by (ng_idx, ratio_idx).
        groups = Dict{Tuple{Int,Int}, Any}()
        Ec = NaN
        for p in 1:n_points
            g  = f["point_" * lpad(p, 4, '0')]
            ga = HDF5.attributes(g)
            groups[(read(ga["ng_idx"]), read(ga["ratio_idx"]))] = g
            Ec = read(ga["Ej"]) / read(ga["ej_ec_ratio"])   # Ec is fixed
        end
        ratio_to_wdwq(r) = omega_d / (sqrt(8 * r * Ec * Ec) - Ec)

        if length(ratios) == 1
            # --- 1D: line figures, one set per (n_g, reference) -------------
            for m in eachindex(ngs), ref in refs
                g     = groups[(m, 1)]
                n_g   = read(HDF5.attributes(g)["n_g"])
                stark = read(g["delta_omega_ratio"])
                quasi = read(g["quasienergies_$ref"])
                theta = read(g["hybridization_$ref"])
                tag   = "ng" * lpad(m, 3, '0')
                _plot_spectrum(amp, quasi, n_g, ref, omega_d,
                               joinpath(outdir, "floquet_spectrum_$(tag)_ref_$(ref).png"))
                _plot_hybridization(amp, theta, n_g, ref,
                                    "charge drive amp zeta (GHz)",
                                    joinpath(outdir, "hybridization_$(tag)_ref_$(ref).png"))
                # Same data on FIG. S9's power axis (arXiv:2501.09161 Eq. S37).
                _plot_hybridization(stark, theta, n_g, ref,
                                    "AC Stark shift delta_omega / omega_q",
                                    joinpath(outdir, "hybridization_stark_$(tag)_ref_$(ref).png"))
            end
        else
            # --- 2D: Theta maps, one per (n_g, reference, state) ------------
            for m in eachindex(ngs), ref in refs, state in (0, 1)
                theta_map = Matrix{Float64}(undef, length(ratios), length(amp))
                local n_g
                for r in eachindex(ratios)
                    g = groups[(m, r)]
                    n_g = read(HDF5.attributes(g)["n_g"])
                    theta_map[r, :] = read(g["hybridization_$ref"])[:, state + 1]
                end
                tag = "ng" * lpad(m, 3, '0')
                _plot_theta_map(ratios, amp, theta_map, n_g, ref, state,
                                omega_d, Ec, ratio_to_wdwq,
                                joinpath(outdir, "map_theta_state$(state)_$(tag)_ref_$(ref).png"))
            end
        end
    end
    println("[done] figures written under ", outdir)
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_results(isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1]))
end
