#!/usr/bin/env julia
# MIST study -- compute entry (case-directory model). See ../../CONVENTIONS.md.
#
# Usage:
#   julia studies/mist/run.jl [<case-dir>]
#
# <case-dir> is a directory containing fixed-name `device_config.toml` and
# `task_config.toml`; results are written to `<case-dir>/output/`. With no
# argument it runs the bundled `example/` case directory (environment check).
#
# Compute only: this writes raw results (HDF5). Use export.jl to make figures.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))   # repo root (holds Project.toml)
using SCQ                                                # package primitives

# The MIST workflow lives in this study folder, not in the package (CONVENTIONS.md).
include(joinpath(@__DIR__, "workflow.jl"))
using .MISTOrchestrator

"""
    main(case=<example/>) -> result

Run the MIST pipeline on a case directory (device_config.toml + task_config.toml),
writing raw HDF5 under <case>/output/ and returning the `run_mist_task` result.
Re-callable from a warm REPL (see dev/repl.jl) so the (large) compile cost is
paid once, not on every run.
"""
function main(case::AbstractString = joinpath(@__DIR__, "example"))
    # --- resolve the case directory --------------------------------------------
    case = abspath(case)
    isdir(case) || error("case directory not found: $case")
    device_path = joinpath(case, "device_config.toml")
    task_path   = joinpath(case, "task_config.toml")
    (isfile(device_path) && isfile(task_path)) || error(
        "case dir must contain device_config.toml and task_config.toml: $case")

    # --- load config and map onto the storage layout under <case>/output/ ------
    cfg = load_mist_config(device_path, task_path)
    data_root   = joinpath(case, "output")
    device_name = "device"
    task_name   = cfg.metadata === nothing ? "mist" :
                  String(get(cfg.metadata, :experiment_name, "mist"))

    println("MIST run")
    println("  case       = ", case)
    println("  experiment = ", task_name)
    field = cfg.photon !== nothing ? "n(t) = $(cfg.photon.shape) (given)" :
            cfg.pulse  !== nothing ? "pulse = $(cfg.pulse.pulse_shape)" : "constant drive"
    println("  sweep      = ", cfg.sweep.mode, " | floquet = ", cfg.floquet.method,
            " | field = ", field)

    result = run_mist_task(cfg; data_root = data_root, device_name = device_name,
                           task_name = task_name, verbose = true)

    println("\n[done] outputs under: ", result.paths.task_root)
    return result
end

# Script mode: `julia run.jl [<case-dir>]`. The guard stops auto-execution when
# this file is `include`d into a warm REPL, so you can call `main(case)` yourself.
if abspath(PROGRAM_FILE) == @__FILE__
    main(isempty(ARGS) ? joinpath(@__DIR__, "example") : ARGS[1])
end
