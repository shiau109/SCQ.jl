#!/usr/bin/env julia
# isolated_q / transmon_spectrum -- compute + plot entry. julia run.jl [<case-dir>]
#
# Small calculation: raw-data (HDF5) saving is intentionally skipped (a sanctioned
# exception to CONVENTIONS.md sec.5); this entry computes and writes the figure
# straight to <case>/output/plots/. Re-callable from a warm REPL (see dev/repl.jl).

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie
include(joinpath(@__DIR__, "workflow.jl"))
using .TransmonSpectrumStudy

# Per-level color palette (same color for a level's exact + Duffing curve).
const LEVEL_COLORS = [:steelblue, :crimson, :seagreen, :darkorange,
                      :purple, :goldenrod, :teal, :sienna]

"""
    main(case=<example/>) -> outfig

Run the transmon eigen-spectrum sweep on a case directory (device_config.toml +
task_config.toml) and save the spectrum figure to <case>/output/plots/.
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    cfg  = load_transmon_spectrum_config(joinpath(case, "device_config.toml"),
                                         joinpath(case, "task_config.toml"))
    res  = run_transmon_spectrum(cfg)

    xlab = res.variable == "ng" ? "gate charge n_g" : "Ej/Ec"
    nlev = size(res.eigenvalues, 2)
    fig  = Figure(size = (640, 460))
    ax   = Axis(fig[1, 1]; xlabel = xlab, ylabel = "E_m - E_0 (GHz)",
                title = "Transmon spectrum vs $(res.variable)  (solid: exact, dashed: Duffing)")
    for k in 1:nlev
        c = LEVEL_COLORS[mod1(k, length(LEVEL_COLORS))]
        lines!(ax, res.sweep_vals, res.eigenvalues[:, k];         color = c, linewidth = 1.6)
        lines!(ax, res.sweep_vals, res.eigenvalues_duffing[:, k]; color = c,
               linestyle = :dash, linewidth = 1.2)
    end

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)
    outfig = joinpath(outdir, "transmon_spectrum.png")
    save(outfig, fig)
    println("transmon_spectrum: ", length(res.sweep_vals), " points x ", nlev,
            " levels (", res.variable, ")")
    println("[done] -> ", outfig)
    return outfig
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
