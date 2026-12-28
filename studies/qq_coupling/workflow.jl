# Static ZZ and exchange shift of two coupled transmons while one of them is tuned: the dressed
# levels of the full model, next to the second-order formula.

module QQCoupling

using SCQ

function read_case(dir)
    c = open_case(dir; sections = ("sweep",))
    sw = section(c, "sweep"; required = ("pair", "tune"), optional = ("f01", "flux"))
    length(sw["pair"]) == 2 || throw(ArgumentError("[sweep] pair takes two elements"))
    a, b = (task_element(c, x, "[sweep] pair") for x in sw["pair"])
    e = task_element(c, sw["tune"], "[sweep] tune")
    haskey(sw, "f01") != haskey(sw, "flux") || throw(ArgumentError("[sweep]: give f01 or flux"))
    phi = haskey(sw, "flux") ? axis(sw["flux"], "[sweep] flux") :
          [flux_for(c.device, c.op, e, f) for f in axis(sw["f01"], "[sweep] f01")]
    return (; c, a, b, e, phi)
end

function run_case(dir)
    (; c, a, b, e, phi) = read_case(dir)
    n = length(phi)
    cols = Dict(k => fill(NaN, n) for k in ("f01_a", "f01_b", "g01", "zz", "zz_perturbative", "shift_a"))
    for (i, x) in enumerate(phi)
        sys = assemble(c.device, at_point(c.op, e; flux = x), c.spec)
        A, B = sys.locals[a].E, sys.locals[b].E
        J = predict(sys, :g01, [a, b])
        D, al, bl = A[2] - B[2], A[3] - 2A[2], B[3] - 2B[2]
        cols["f01_a"][i], cols["f01_b"][i], cols["g01"][i] = A[2], B[2], J
        cols["zz_perturbative"][i] = 2J^2 * (1 / (D - bl) - 1 / (D + al))
        try                                  # a level without a name leaves a gap
            sp = diagonalize(sys)
            cols["shift_a"][i] = predict(sp, :f01, a) - A[2]
            cols["zz"][i] = predict(sp, :zz, [a, b])
        catch err
            err isa AmbiguousLabel || rethrow()
        end
    end
    out = write_result(results_path(c), case_provenance(c),
        merge(Dict("flux" => (phi, "Phi0")), Dict(k => (v, "GHz") for (k, v) in cols));
        attrs = Dict("a" => string(a), "b" => string(b), "tuned" => string(e)))
    println("qq_coupling: $n points, $(count(isnan, cols["zz"])) without a ZZ (crossings) -> ", out)
    return out
end

end # module QQCoupling
