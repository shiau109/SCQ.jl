# What a measurement would see against a standing bias or against ng: any observable of
# SCQ.Observables, from the full model, at every point of one axis. The web page's exploration calls
# `sweep_bias` with the same arguments, so a saved exploration is this study.

module BiasSweep

using SCQ

"""`"chi q1 r1"` -> `(:chi, [:q1, :r1])`, checked against the model."""
function read_question(c, text)
    w = split(text)
    length(w) >= 2 || throw(ArgumentError("[observe] $(repr(text)): write an observable and its elements, as in \"f01 q1\""))
    o = Symbol(w[1])
    o in PREDICTABLE || throw(ArgumentError("[observe] $(repr(text)): unknown observable $o; known: $(join(PREDICTABLE, ", "))"))
    return o, [task_element(c, e, "[observe] $(repr(text))") for e in w[2:end]]
end

function read_case(dir)
    c = open_case(dir; sections = ("sweep", "observe"))
    s = section(c, "sweep"; required = ("values",), optional = ("line", "ng"))
    haskey(s, "line") != haskey(s, "ng") || throw(ArgumentError("[sweep]: give line (a flux line) or ng (a transmon)"))
    if haskey(s, "line")
        l = Symbol(s["line"])
        get(c.device.controls, l, nothing) isa SCQ.Devices.FluxLine ||
            throw(ArgumentError("[sweep] line: $l is not a flux line of the device; it has $(join(control_names(c.device), ", "))"))
        what = (:line, l)
    else
        what = (:ng, task_element(c, s["ng"], "[sweep] ng"))
    end
    asked = section(c, "observe"; required = ("list",))["list"]
    asked isa AbstractVector && !isempty(asked) || throw(ArgumentError("[observe] list: a list such as [\"f01 q1\", \"alpha q1\"]"))
    xs, questions = axis(s["values"], "[sweep] values"), [read_question(c, q) for q in asked]
    # a target of the wrong type, a missing parameter or an ng nobody knows shows at any point
    ask_all(c.device, at(c.op, what, xs[div(end + 1, 2)]), c.spec, questions)
    return (; c, what, xs, questions)
end

"""The operating point with the swept quantity at `x`."""
at(op, what, x) = what[1] == :line ? OpPoint(merge(op.settings, Dict{Symbol,Any}(what[2] => Float64(x)))) : at_point(op, what[2]; ng = x)

"""
The answers at one point, from one diagonalization; NaN where a level has no name (a crossing), or where an
element is no transmon any more (half a flux quantum of a symmetric SQUID).
"""
function ask_all(d, op, spec, questions)
    sp = try
        diagonalize(assemble(d, op, spec))
    catch err
        err isa NotATransmon || rethrow()
        return fill(NaN, length(questions))
    end
    return map(questions) do (o, targets)
        try
            predict(sp, o, targets)
        catch err
            err isa AmbiguousLabel || rethrow()
            NaN
        end
    end
end

"""Every question (row) at every point (column)."""
function sweep_bias(d, op, spec, what, xs, questions)
    out = Matrix{Float64}(undef, length(questions), length(xs))
    Threads.@threads for i in eachindex(xs)
        out[:, i] = ask_all(d, at(op, what, xs[i]), spec, questions)
    end
    return out
end

label((o, targets)) = join((o, targets...), " ")
unit_of((o, _)) = SCQ.Params.CANONICAL_UNIT[SCQ.Records.OBSERVABLE_KIND[o]]

function run_case(dir)
    k = read_case(dir)
    y = sweep_bias(k.c.device, k.c.op, k.c.spec, k.what, k.xs, k.questions)
    out = write_result(results_path(k.c), case_provenance(k.c), Dict(
        "x" => (k.xs, k.what[1] == :line ? "V" : ""), "values" => (y, ""), "questions" => (label.(k.questions), ""),
        "units" => (unit_of.(k.questions), "")); attrs = Dict("swept" => k.what[1] == :line ? string(k.what[2]) : "ng of $(k.what[2])"))
    println("bias_sweep: $(length(k.xs)) points, $(count(isnan, y)) without a value (crossings) -> ", out)
    return out
end

end # module BiasSweep
