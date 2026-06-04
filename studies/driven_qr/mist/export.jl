#!/usr/bin/env julia
# MIST study -- export entry (figures from results). See ../../../CONVENTIONS.md.
#
# Usage:
#   julia studies/driven_qr/mist/export.jl [<case-dir>]
#
# Reads the results that run.jl wrote under <case-dir>/output/ and saves figures
# next to them. With no argument it uses the bundled example/ case directory.
#
# This is the volatile "parser" layer: it only reads on-disk results and plots,
# so changing figure/export formats here never touches compute or the package.
# It depends on SCQ primitives only (no workflow.jl).

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))   # repo root (holds Project.toml)
using SCQ
using CairoMakie, Statistics

case = isempty(ARGS) ? joinpath(@__DIR__, "example") : abspath(ARGS[1])
cfg  = load_mist_config(joinpath(case, "device_config.toml"),
                        joinpath(case, "task_config.toml"))
data_root   = joinpath(case, "output")
device_name = "device"
task_name   = cfg.metadata === nothing ? "mist" :
              String(get(cfg.metadata, :experiment_name, "mist"))
paths = task_paths(data_root, device_name, task_name)

function plot_mode_populations(times, pops_mat, title_str, outfile)
    n_modes = size(pops_mat, 2)
    fig = Figure(size = (700, 380))
    ax  = Axis(fig[1, 1]; title = title_str, xlabel = "time (ns)", ylabel = "population")
    for k in 1:n_modes
        lines!(ax, times, pops_mat[:, k]; label = "mode $(k-1)", linewidth = 1.5)
    end
    lines!(ax, times, vec(sum(pops_mat, dims = 2));
           label = "sum", color = :black, linewidth = 2.5, linestyle = :dash)
    axislegend(ax; position = :rc)
    save(outfile, fig)
    println("  saved ", outfile)
end

if cfg.sweep.mode == "list"
    for p in expand_sweep(cfg.sweep)
        pp = point_paths(paths, p)
        isfile(pp.populations) || (println("  [skip] missing ", pp.populations); continue)
        pops = read_populations(pp.populations)
        mkpath(pp.plots_dir)
        for ref in keys(pops.inits[0].floquet_pops), init in (0, 1)
            plot_mode_populations(pops.times, pops.inits[init].floquet_pops[ref],
                "Floquet-mode populations | init |$init>, ref=$ref, n_g=$(p.n_g), amp=$(p.transmission_amp)",
                joinpath(pp.plots_dir, "floquet_populations_ref_$(ref)_init$(init).png"))
        end
        # intracavity photon number
        fig = Figure(size = (700, 320))
        ax  = Axis(fig[1, 1]; title = "Intracavity photon number | n_g=$(p.n_g), amp=$(p.transmission_amp)",
                   xlabel = "time (ns)", ylabel = "<n>(t)")
        lines!(ax, pops.times, pops.n_bar_g; label = "|g>", linewidth = 2)
        lines!(ax, pops.times, pops.n_bar_e; label = "|e>", linewidth = 2, linestyle = :dash)
        axislegend(ax; position = :rt)
        save(joinpath(pp.plots_dir, "intracavity_n_bar.png"), fig)
        println("  saved ", joinpath(pp.plots_dir, "intracavity_n_bar.png"))
    end
else  # grid
    isfile(paths.grid_summary_h5) || error("missing grid summary: $(paths.grid_summary_h5)")
    s = read_grid_summary(paths.grid_summary_h5)
    grid_plots_dir = joinpath(paths.grid_root, "plots"); mkpath(grid_plots_dir)
    for ref in keys(s.inits[0].pops)
        final_pop = s.inits[0].pops[ref][:, :, end, 1]   # (n_ng, n_amp)
        fig = Figure(size = (640, 420))
        ax  = Axis(fig[1, 1]; title = "Final |0>-mode population | init |0>, ref=$ref",
                   xlabel = "n_g", ylabel = "transmission_amp")
        hm = heatmap!(ax, s.n_g_axis, s.transmission_amp_axis, final_pop; colorrange = (0.0, 1.0))
        Colorbar(fig[1, 2], hm, label = "P(mode 0, t = end)")
        save(joinpath(grid_plots_dir, "heatmap_final_pop_mode0_ref_$(ref).png"), fig)
        println("  saved ", joinpath(grid_plots_dir, "heatmap_final_pop_mode0_ref_$(ref).png"))
    end
end

println("[done] figures written under ", data_root)
