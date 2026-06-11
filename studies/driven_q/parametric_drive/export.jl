#!/usr/bin/env julia
# driven_q / parametric_drive -- export entry. julia export.jl [<case-dir>]
# Single run -> populations vs time. Sweep -> |e,0> population heatmap.
# Frequency sweep -> also a "virtual experiment" file (ds_sim.h5) for the
#   scqat ParametricDriveDecoherenceEstimator (see export_fake_data below).
# `plot_results(case)` / `export_fake_data(case)` + script-guard: re-callable
# in a warm/Revise session.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using CairoMakie, HDF5

function plot_results(case = joinpath(@__DIR__, "example"))
    outfile = joinpath(case, "output", "results.h5")
    isfile(outfile) || error("missing results (run run.jl first): $outfile")

    labels = ["|e,0>", "|g,0>", "|e,1>", "|g,1>"]
    cols   = [:royalblue, :crimson, :seagreen, :darkorange]
    outdir = joinpath(case, "output", "plots"); mkpath(outdir)

    return h5open(outfile, "r") do f
        tlist = read(f["tlist"])
        mode  = read(HDF5.attributes(f)["mode"])
        if mode == "single"
            E = read(f["expect"])                  # (n_states, n_times)
            fig = Figure(size = (640, 400))
            ax  = Axis(fig[1, 1]; xlabel = "time (ns)", ylabel = "population",
                       title = "Parametric drive: state populations")
            for s in axes(E, 1)
                lines!(ax, tlist, E[s, :]; label = labels[s], color = cols[s])
            end
            axislegend(ax; position = :rt)
            outfig = joinpath(outdir, "populations.png")
            save(outfig, fig); println("[done] -> ", outfig)
            fig
        else
            A  = read(f["all_expect"])             # (n_states, n_times, n_sweep)
            sv = read(f["sweep_vals"])
            fig = Figure(size = (700, 460))
            ax  = Axis(fig[1, 1]; xlabel = "time (ns)", ylabel = "sweep value (rad/ns)",
                       title = "|e,0> population vs (time, sweep)")
            hm = heatmap!(ax, tlist, sv, A[1, :, :]; colormap = :viridis)
            Colorbar(fig[1, 2], hm, label = "P(|e,0>)")
            outfig = joinpath(outdir, "population_heatmap.png")
            save(outfig, fig); println("[done] -> ", outfig)
            fig
        end
    end
end

# Export a frequency sweep as "virtual experiment" data for the scqat estimator.
#
# Rationale: a parametric frequency sweep measures the same observable a real
# device run does -- the qubit |1> population rho_11(t) at each driving frequency
# -- so emitting it in the experiment's (driving_frequency, driving_time, rho_11)
# shape lets the SAME scqat ParametricDriveDecoherenceEstimator analyse sim and
# hardware with no special-casing ("simulation = virtual experiment"). This is a
# derived-data export (parser side), distinct from the physics `results.h5`.
#
# rho_11 = P(|e,0>) + P(|e,1>) (qubit excited, summed over the resonator), i.e.
# states 1 + 3 in `build_projectors` order; driving_frequency is the angular
# flux-modulation sweep converted to Hz. Writes <case>/output/ds_sim.h5.
function export_fake_data(case = joinpath(@__DIR__, "example"))
    infile = joinpath(case, "output", "results.h5")
    isfile(infile) || error("missing results (run run.jl first): $infile")

    return h5open(infile, "r") do f
        mode = read(HDF5.attributes(f)["mode"])
        if mode != "sweep"
            println("[skip] export_fake_data: needs a sweep run (got mode=$mode); add a [sweep] block.")
            return nothing
        end
        sweep_param = read(HDF5.attributes(f)["sweep_param"])
        if !(sweep_param in ("omega_flux", "omega_m"))
            println("[skip] export_fake_data: needs a frequency sweep (omega_flux/omega_m); got '$sweep_param'.")
            return nothing
        end

        A  = read(f["all_expect"])                 # (n_states=4, n_times, n_sweep)
        t  = read(f["tlist"])                       # ns
        sv = read(f["sweep_vals"])                  # angular GHz (rad/ns)

        # rho_11 = P(|e,0>) + P(|e,1>) = states 1 + 3 (build_projectors order).
        rho_11            = permutedims(A[1, :, :] .+ A[3, :, :], (2, 1))  # (n_freq, n_time)
        driving_frequency = sv ./ (2π) .* 1e9       # Hz
        driving_time      = collect(Float64, t)     # ns

        outfile = joinpath(case, "output", "ds_sim.h5")
        h5open(outfile, "w") do g
            g["rho_11"]            = Array{Float64}(rho_11)
            g["driving_frequency"] = Array{Float64}(driving_frequency)
            g["driving_time"]      = driving_time
            HDF5.attributes(g)["source"]      = "SCQ.jl driven_q/parametric_drive (virtual experiment)"
            HDF5.attributes(g)["sweep_param"] = sweep_param
            HDF5.attributes(g)["rho_11_def"]  = "P(|e,0>) + P(|e,1>)"
        end
        println("[done] -> ", outfile)
        outfile
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    case = isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1])
    plot_results(case)
    export_fake_data(case)
end
