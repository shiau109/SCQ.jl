# Levels of one transmon against its gate charge or its Ej/Ec, from the full charge model, next
# to the Duffing model that has the same f01 and anharmonicity at every point.

module TransmonSpectrum

using SCQ

"""The device with `Ej = ratio * Ec` (a design question: the twin's own Ej is replaced)."""
function with_ratio(d, e, ratio)
    key = element(d, e).type == "transmon" ? :Ej : :Ej_max
    return with_params(d, Dict((e, key) => Param(Fixed(ratio * nominal(d, e, :Ec)), :freq; source = "swept")))
end

function read_case(dir)
    c = open_case(dir; sections = ("sweep",))
    sw = section(c, "sweep"; required = ("element", "variable", "values"))
    e, var, x = task_element(c, sw["element"], "[sweep] element"), sw["variable"], axis(sw["values"], "[sweep] values")
    var in ("ng", "ej_ec_ratio") || throw(ArgumentError("[sweep] variable must be ng or ej_ec_ratio, got $(repr(var))"))
    return (; c, e, var, x)
end

function run_case(dir)
    (; c, e, var, x) = read_case(dir)
    rep = c.spec.reps[e]
    levels(d, op, r) = local_model(d, e, resolve(d, op), r).E
    at(v) = var == "ng" ? (c.device, at_point(c.op, e; ng = v)) : (with_ratio(c.device, e, v), c.op)
    exact = reduce(hcat, levels(at(v)..., rep) for v in x)
    duffing = reduce(hcat, levels(at(v)..., Duffing(rep.nlevels; ncut = rep.ncut)) for v in x)
    out = write_result(results_path(c), case_provenance(c), Dict(
        "x" => (x, ""), "levels" => (exact, "GHz"), "levels_duffing" => (duffing, "GHz"));
        attrs = Dict("variable" => var, "element" => string(e)))
    println("transmon_spectrum: $(length(x)) points -> ", out)
    return out
end

end # module TransmonSpectrum
