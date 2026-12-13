#!/usr/bin/env julia
# studies/readout_pulse_shaping -- figures: julia export.jl [<case-dir>]

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
using SCQ, CairoMakie

function plot_results(case = joinpath(@__DIR__, "example"))
    r, _, a = read_result(joinpath(case, "output", "results.h5"))
    t = r["t"] ./ 1e3
    fig = Figure(size = (900, 640))
    ax = Axis(fig[1, 1:2]; ylabel = "envelope")
    lines!(ax, t, r["envelope_re"]; label = "I")
    lines!(ax, t, r["envelope_im"]; label = "Q")
    axislegend(ax)
    n = r["field_re"] .^ 2 .+ r["field_im"] .^ 2
    ax = Axis(fig[2, 1]; xlabel = "t (us)", ylabel = "photon number")
    iq = Axis(fig[2, 2]; xlabel = "Re alpha", ylabel = "Im alpha", aspect = DataAspect())
    for s in 1:2
        lines!(ax, t, n[s, :]; label = "qubit in |$(s - 1)>")
        lines!(iq, r["field_re"][s, :], r["field_im"][s, :])
    end
    vlines!(ax, a["edges"] ./ 1e3; color = (:gray, 0.5), linestyle = :dot)
    axislegend(ax)
    path = joinpath(mkpath(joinpath(case, "output", "plots")), "readout_pulse.png")
    save(path, fig)
    println("-> ", path)
    return fig
end

abspath(PROGRAM_FILE) == @__FILE__() && plot_results(ARGS...)
