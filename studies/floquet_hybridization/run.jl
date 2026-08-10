#!/usr/bin/env julia
# studies/floquet_hybridization -- compute entry. julia run.jl [<case-dir>]
#
# <case-dir> holds fixed-name device_config.toml + task_config.toml; results go
# to <case-dir>/output/results.h5. With no argument it runs the bundled
# example/ (environment check). Compute only: use export.jl for figures.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))   # repo root (holds Project.toml)
using SCQ, HDF5
include(joinpath(@__DIR__, "workflow.jl"))
using .FloquetHybridizationStudy

"""
    main(case=<example/>) -> outfile

Run the Floquet-hybridization scan on a case directory, writing
<case>/output/results.h5. Re-callable from a warm REPL (see dev/repl.jl).
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    case = abspath(case)
    isdir(case) || error("case directory not found: $case")
    cfg = load_floquet_hybridization_config(joinpath(case, "device_config.toml"),
                                            joinpath(case, "task_config.toml"))

    println("floquet_hybridization run")
    println("  case       = ", case)
    println("  omega_d    = ", cfg.drive.physicsParams.omega_d, " GHz")
    println("  amp grid   = 0 .. ", cfg.floquet.charge_amp_max,
            " (step ", cfg.floquet.charge_amp_step, ")")
    println("  references = ", join(cfg.floquet.reference, ", "))
    # Threads are opt-in (`julia -t auto`); print so a silent fallback to a
    # single thread is visible rather than just looking slow.
    println("  threads    = ", Threads.nthreads(),
            Threads.nthreads() == 1 ? "  (serial -- start julia with -t auto)" : "")

    t0  = time()
    res = run_floquet_hybridization(cfg; verbose = true)
    println("  elapsed    = ", round(time() - t0; digits = 1), " s")

    outdir = joinpath(case, "output"); mkpath(outdir)
    outfile = joinpath(outdir, "results.h5")
    h5open(outfile, "w") do f
        # Shared across every point.
        f["amp_grid"]         = res.amp_grid          # zeta (GHz), length n_amp
        f["n_g_axis"]         = res.n_g_axis
        f["ej_ec_ratio_axis"] = res.ej_ec_ratio_axis
        attrs = HDF5.attributes(f)
        attrs["omega_d"]     = res.omega_d
        attrs["references"]  = join(res.references, ",")
        attrs["n_points"]    = length(res.points)
        attrs["n_ng"]        = length(res.n_g_axis)
        attrs["n_ej_ec"]     = length(res.ej_ec_ratio_axis)
        # One group per (n_g, ej_ec_ratio) point. omega_q -- and hence the
        # Eq. S37 Stark ratio -- depends on Ej, so both are stored per point
        # rather than once at the root.
        for (p, e) in enumerate(res.points)
            g = create_group(f, "point_" * lpad(p, 4, '0'))
            ga = HDF5.attributes(g)
            ga["n_g"]                  = e.n_g
            ga["ej_ec_ratio"]          = e.ej_ec_ratio
            ga["Ej"]                   = e.Ej
            ga["omega_q"]              = e.omega_q
            ga["omega_d_over_omega_q"] = e.omega_d_over_omega_q
            ga["ng_idx"]               = e.ng_idx
            ga["ratio_idx"]            = e.ratio_idx
            g["delta_omega_ratio"] = e.delta_omega_ratio   # per amp
            g["mapping"]           = collect(Int, e.mapping)
            for ref in res.references
                g["quasienergies_$ref"] = e.quasienergies[ref]  # (n_amp, n_modes)
                g["hybridization_$ref"] = e.hybridization[ref]  # (n_amp, n_modes)
            end
        end
    end
    n_modes = size(res.points[1].quasienergies[res.references[1]], 2)
    println("floquet_hybridization: ", length(res.n_g_axis), " n_g x ",
            length(res.ej_ec_ratio_axis), " Ej/Ec x ",
            length(res.amp_grid), " amps x ", n_modes, " modes  (",
            length(res.points), " points)")
    println("[done] -> ", outfile)
    return outfile
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
