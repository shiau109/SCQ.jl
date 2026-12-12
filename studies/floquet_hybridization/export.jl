#!/usr/bin/env julia
# studies/floquet_hybridization -- figures: julia export.jl [<case-dir>]
# One Ej/Ec: spectra and Theta against the amplitude. Several: maps of Theta over (Ej/Ec, amplitude).

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie

const FLOOR = 1e-12                    # Theta can be 0, and the axes are logarithmic

function plot_lines(r, a, m, j, outdir)
    tag = "ng$(r["ng"][m])_$(r["reference"][j])"
    fig = Figure(size = (760, 900))
    ax = Axis(fig[1, 1]; ylabel = "quasienergy (GHz)", title = "ng = $(r["ng"][m]), reference $(r["reference"][j])")
    for k in axes(r["quasienergy"], 2)
        scatter!(ax, r["amp"], r["quasienergy"][:, k, m, 1, j]; markersize = 4)
    end
    for (row, x, label) in ((2, r["amp"], "charge drive amplitude (GHz)"), (3, r["stark_ratio"][:, m, 1], "ac Stark shift / f01 (Eq. S37)"))
        ax = Axis(fig[row, 1]; yscale = log10, xlabel = label, ylabel = "Theta")
        for s in 1:2
            lines!(ax, x, max.(r["theta"][:, s, m, 1, j], FLOOR); label = "|$(s - 1)>")
        end
        hlines!(ax, [0.5]; color = :gray, linestyle = :dash)
        row == 2 && axislegend(ax; position = :rb)
    end
    save(joinpath(outdir, "floquet_$tag.png"), fig)
end

function plot_map(r, a, m, j, s, outdir)
    z = log10.(max.(r["theta"][2:end, s, m, :, j], FLOOR))'            # Theta is 0 at zero amplitude
    fig = Figure(size = (900, 540))
    ax = Axis(fig[1, 1]; xlabel = "Ej/Ec", ylabel = "charge drive amplitude (GHz)",
              title = "Theta of |$(s - 1)>, ng = $(r["ng"][m]), reference $(r["reference"][j])")
    hm = heatmap!(ax, r["ej_ec_ratio"], r["amp"][2:end], z; colormap = :magma, colorrange = (max(minimum(z), maximum(z) - 5), maximum(z)))
    Colorbar(fig[1, 2], hm; label = "log10 Theta")
    band = [((a["f_drive"] / x / a["Ec"] + 1)^2) / 8 for x in (1.8, 1.2)]
    vlines!(ax, band; color = :cyan, linestyle = :dash)               # f_drive / f01 = 1.8 and 1.2, the range of FIG. S9
    xlims!(ax, extrema(r["ej_ec_ratio"])...)
    save(joinpath(outdir, "theta_map_$(s - 1)_ng$(r["ng"][m])_$(r["reference"][j]).png"), fig)
end

function plot_results(case = joinpath(@__DIR__, "example"))
    r, _, a = read_result(joinpath(case, "output", "results.h5"))
    outdir = mkpath(joinpath(case, "output", "plots"))
    for m in eachindex(r["ng"]), j in eachindex(r["reference"])
        length(r["ej_ec_ratio"]) == 1 ? plot_lines(r, a, m, j, outdir) : foreach(s -> plot_map(r, a, m, j, s, outdir), 1:2)
    end
    println("-> ", outdir)
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
