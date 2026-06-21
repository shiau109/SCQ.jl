#!/usr/bin/env julia
# isolated_q / duffing_to_transmon -- compute + plot entry. julia run.jl [<case-dir>]
#
# Small calculation: raw-data (HDF5) saving is intentionally skipped (a sanctioned
# exception to CONVENTIONS.md sec.5); this entry computes and writes the three
# figures straight to <case>/output/plots/. Re-callable from a warm REPL
# (see dev/repl.jl) so the compile cost is paid once.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie
include(joinpath(@__DIR__, "workflow.jl"))
using .DuffingToTransmonStudy

"""
    main(case=<example/>) -> outdir

Run the Duffing -> transmon characterization on a case directory
(device_config.toml + task_config.toml) and save three PNGs to <case>/output/plots/.
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    cfg  = load_duffing_to_transmon_config(joinpath(case, "device_config.toml"),
                                           joinpath(case, "task_config.toml"))
    res  = run_duffing_to_transmon(cfg)

    outdir = joinpath(case, "output", "plots"); mkpath(outdir)

    # Fig 1: fitted Ej, Ec vs gate charge ng.
    fig1 = Figure(size = (560, 420))
    ax1  = Axis(fig1[1, 1]; xlabel = "gate charge n_g", ylabel = "energy (GHz)",
                title = "Fitted transmon Ej, Ec vs n_g  (omega=$(res.omega), alpha=$(res.alpha))")
    lines!(ax1, res.ng, res.Ej; color = :steelblue, label = "Ej")
    lines!(ax1, res.ng, res.Ec; color = :crimson,   label = "Ec")
    axislegend(ax1; position = :rc)
    f1 = joinpath(outdir, "ej_ec_vs_ng.png"); save(f1, fig1)

    # Fig 2: spectrum vs level index -- Duffing model vs exact transmon (ng=0, 0.5).
    fig2 = Figure(size = (560, 440))
    ax2  = Axis(fig2[1, 1]; xlabel = "level index", ylabel = "E_m - E_0 (GHz)",
                title = "Spectrum: Duffing model vs exact transmon")
    scatterlines!(ax2, res.index, res.lambda_duffing; color = :black,     label = "Duffing model")
    scatterlines!(ax2, res.index, res.lambda_ng0;     color = :steelblue, label = "transmon ng=0")
    scatterlines!(ax2, res.index, res.lambda_ng5;     color = :crimson,   label = "transmon ng=0.5")
    axislegend(ax2; position = :lt)
    f2 = joinpath(outdir, "levels_duffing_vs_transmon.png"); save(f2, fig2)

    # Fig 3: deviation from the Duffing reference (zero line).
    fig3 = Figure(size = (560, 440))
    ax3  = Axis(fig3[1, 1]; xlabel = "level index", ylabel = "E_transmon - E_Duffing (GHz)",
                title = "Deviation from Duffing model (reference)")
    hlines!(ax3, [0.0]; color = :black, linestyle = :dash)
    scatterlines!(ax3, res.index, res.lambda_ng0 .- res.lambda_duffing; color = :steelblue, label = "ng=0")
    scatterlines!(ax3, res.index, res.lambda_ng5 .- res.lambda_duffing; color = :crimson,   label = "ng=0.5")
    axislegend(ax3; position = :lt)
    f3 = joinpath(outdir, "levels_difference.png"); save(f3, fig3)

    println("duffing_to_transmon: ng=0 -> Ej=$(res.EjEc_ng0[1]), Ec=$(res.EjEc_ng0[2]); ",
            "ng=0.5 -> Ej=$(res.EjEc_ng5[1]), Ec=$(res.EjEc_ng5[2])")
    println("[done] -> ", outdir)
    return outdir
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
