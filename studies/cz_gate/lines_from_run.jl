#!/usr/bin/env julia
# studies/cz_gate -- the `tails` of a flux line from SCQO runs, printed for [lines]:
#
#   julia lines_from_run.jl <cryoscope run folder> [--target q2] [--n 3]
#         [--filter "-0.0315,53.8 0.01,300"] [--together] [--tail <qubit_ramsey_flux_tail run folder>]
#
# --filter: the filter to put in front of the line as this run saw it, stage by stage (Qblox); --together: its terms
# are one sum (LF-FEM). Leave it out when the run was taken with the filter that will be used. --tail: adds what the
# cryoscope's window is too short to see; that run must have had the same filter as the cryoscope. Reads only.

import Pkg
Pkg.activate(dirname(Base.current_project(@__DIR__)))
include(joinpath(@__DIR__, "workflow.jl"))

function main(args)
    run, opt, i = "", Dict{String,Any}(), 1
    while i <= length(args)
        a = args[i]
        if a == "--together"
            opt[a] = true
        elseif a in ("--target", "--n", "--filter", "--tail")
            i < length(args) || error("$a needs a value")
            opt[a] = args[i += 1]
        else
            isempty(run) && !startswith(a, "--") || error("unknown argument $a")
            run = a
        end
        i += 1
    end
    isempty(run) && error("give the folder of a cryoscope run")
    Z = CZGate
    t, y, target = Z.read_step(run; target = get(opt, "--target", nothing))
    n = parse(Int, get(opt, "--n", "3"))
    show_(T) = "[" * join(["[$(round(A; sigdigits = 4)), $(round(u; sigdigits = 4))]" for (A, u) in T], ", ") * "]"
    println("# $target, $(length(t)) points from $(round(t[1]; digits = 1)) to $(round(Int, t[end])) ns")
    for m in 1:n
        r = Z.step_tails(t, y; n = m)
        println("# $m exponential(s): rms $(round(r.rms; sigdigits = 3))", m == n ? "" : ", " * show_(r.tails))
    end
    r = Z.step_tails(t, y; n)
    println("# share of a step +- error: ", join(["$(round(A; sigdigits = 3)) +- $(round(s; sigdigits = 2)) over $(round(u; sigdigits = 3)) ns" for ((A, u), s) in zip(r.tails, r.sigma)], ", "))
    T = r.tails
    any(x -> x[2] > t[end], T) && println("# NOTE: a time constant is longer than the window; a run of qubit_ramsey_flux_tail (--tail) would tell")
    if haskey(opt, "--tail")
        slow = Z.read_tail(opt["--tail"]; target)
        println("# from the long pulse: ", show_(slow))
        T = [filter(x -> x[2] < t[end], T); slow]
    end
    if haskey(opt, "--filter")
        f = [Tuple(parse.(Float64, split(x, ","))) for x in split(opt["--filter"])]
        T = Z.behind(T, f; together = haskey(opt, "--together"))
        println("# behind the filter ", show_(f))
    end
    println("{ tails = ", show_(T), " }")
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
