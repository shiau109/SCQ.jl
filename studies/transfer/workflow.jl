# Excitation transfer through coupled elements while couplings are switched, frequencies are
# stepped, or a flux is modulated. One engine for what used to be four studies (switched_transfer,
# tuned_transfer, parametric_drive, parametric_2Q1C); SCQ.Dynamics does the physics.

module Transfer

using SCQ

const PARAMETERS = ("repeat.f01", "repeat.flux", "modulate.freq", "modulate.f01_amp", "modulate.flux_amp")

"""The flux an entry asks for, given directly or as a target f01."""
function _flux(c, op, t, where)
    haskey(t, "f01") != haskey(t, "flux") || throw(ArgumentError("$where: give f01 or flux"))
    return haskey(t, "flux") ? Float64(t["flux"]) : flux_for(c.device, op, Symbol(t["element"]), t["f01"])
end

"""The operating point with every `[idle]` element at its f01."""
function idle_point(c)
    op = c.op
    for (e, f) in section(c, "idle"; optional = string.(element_names(c.device)))
        op = at_point(op, Symbol(e); flux = flux_for(c.device, op, Symbol(e), f))
    end
    return op
end

function read_case(dir)
    c = open_case(dir; sections = ("idle", "run", "gate", "step", "repeat", "modulate", "sweep"))
    run = merge(Dict("dissipation" => false, "dressed" => false, "observe" => "elements"),
                section(c, "run"; required = ("excited", "t_end", "dt"), optional = ("dissipation", "dressed", "observe")))
    run["observe"] in ("elements", "levels") || throw(ArgumentError("[run] observe must be elements or levels"))
    gates = table_array(c, "gate"; required = ("coupling", "t_on", "t_off"))
    steps = table_array(c, "step"; required = ("element", "t_on", "t_off"), optional = ("f01", "flux"))
    mods = table_array(c, "modulate"; required = ("element", "freq"), optional = ("f01_amp", "flux_amp", "phase"))
    rep = haskey(c.task, "repeat") ? merge(Dict("save_at" => "t_off", "states" => false),
        section(c, "repeat"; required = ("element", "count", "t_start", "width", "period"),
                optional = ("f01", "flux", "save_at", "states"))) : nothing
    rep === nothing || rep["save_at"] in ("t_off", "period_end") ||
        throw(ArgumentError("[repeat] save_at must be t_off or period_end"))
    sweep = haskey(c.task, "sweep") ? section(c, "sweep"; required = ("parameter", "values")) : nothing
    if sweep !== nothing
        p = sweep["parameter"]
        p in PARAMETERS || throw(ArgumentError("[sweep] parameter must be one of $(join(PARAMETERS, ", "))"))
        startswith(p, "repeat") && rep === nothing && throw(ArgumentError("[sweep] $p needs a [repeat]"))
        startswith(p, "modulate") && length(mods) != 1 && throw(ArgumentError("[sweep] $p needs exactly one [[modulate]]"))
    end
    return (; c, op = idle_point(c), run, gates, steps, mods, rep, sweep)
end

"""The schedule of one sweep point and the times after each repeated operation."""
function schedule(k, value)
    s, saves = Schedule(), Float64[]
    part, key = value === nothing ? ("", "") : split(k.sweep["parameter"], ".")
    function swept(t)                        # the swept key replaces its alternative (f01 or flux)
        u = copy(t)
        foreach(x -> delete!(u, x), key in ("f01", "flux") ? ("f01", "flux") :
                                    key in ("f01_amp", "flux_amp") ? ("f01_amp", "flux_amp") : ())
        u[String(key)] = value
        return u
    end
    for g in k.gates
        gate!(s, Symbol(g["coupling"]), g["t_on"], g["t_off"])
    end
    for t in k.steps
        step!(s, Symbol(t["element"]), t["t_on"], t["t_off"], _flux(k.c, k.op, t, "[[step]]"))
    end
    if k.rep !== nothing
        r = part == "repeat" ? swept(k.rep) : k.rep
        phi = _flux(k.c, k.op, r, "[repeat]")
        for i in 0:r["count"]-1
            on = r["t_start"] + i * r["period"]
            step!(s, Symbol(r["element"]), on, on + r["width"], phi)
            push!(saves, r["save_at"] == "t_off" ? on + r["width"] : on + r["period"])
        end
    end
    for m0 in k.mods
        m = part == "modulate" ? swept(m0) : m0
        haskey(m, "f01_amp") != haskey(m, "flux_amp") || throw(ArgumentError("[[modulate]]: give f01_amp or flux_amp"))
        e, w, p = Symbol(m["element"]), 2pi * m["freq"], get(m, "phase", 0.0)
        shape = t -> cos(w * t + p)
        modulate!(s, e, haskey(m, "flux_amp") ? (A = m["flux_amp"]; t -> A * shape(t)) :
                        f01_excursion(k.c.device, k.op, e, m["f01_amp"], shape))
    end
    return s, saves
end

"""One evolution: the observables against time, the moving elements' bare f01, and the saved states."""
function run_point(k, value = nothing)
    ts = collect(0:Float64(k.run["dt"]):Float64(k.run["t_end"]))
    s, saves = schedule(k, value)
    m = time_model(k.c.device, k.op, k.c.spec, s, ts; dissipation = k.run["dissipation"])
    if k.run["observe"] == "elements"
        ops, labels = number_operators(m.sys), string.(m.sys.elements)
    else
        ops, labels = level_projectors(m.sys)
        if k.run["dressed"]                  # the projector on the eigenstate with that name
            sp = diagonalize(m.sys)
            ops = map(Iterators.filter(l -> length(l) == length(m.sys.elements), labels)) do l
                v = sp.V[:, dressed_index(sp, Dict(zip(m.sys.elements, parse.(Int, collect(l)))))[1]]
                v * v'
            end
        end
    end
    r = evolve(m, Dict(Symbol(e) => 1 for e in k.run["excited"]), ts; observables = ops, save_at = saves,
               dressed = k.run["dressed"])
    moving = sort!(collect(keys(m.flux)))
    f01 = [local_model(k.c.device, e, resolve(k.c.device, at_point(k.op, e; flux = m.flux[e](t))), Charge(15, 2)).E[2]
           for e in moving, t in ts[1:max(1, length(ts) ÷ 400):end]]
    return (; ts, expect = r.expect, labels, elements = string.(m.sys.elements), saves, states = r.states,
              moving = string.(moving), f01, f01_t = ts[1:max(1, length(ts) ÷ 400):end], ops)
end

function run_case(dir)
    k = read_case(dir)
    xs = k.sweep === nothing ? [nothing] : axis(k.sweep["values"], "[sweep] values")
    rs = Vector{Any}(undef, length(xs))
    Threads.@threads for i in eachindex(xs)          # start julia with -t auto for a sweep
        rs[i] = run_point(k, xs[i])
    end
    r = rs[1]
    stack3(f) = cat((f(q) for q in rs)...; dims = 3)
    data = Dict{String,Any}(
        "t" => (r.ts, "ns"), "labels" => (r.labels, ""), "elements" => (r.elements, ""),
        "expect" => (k.sweep === nothing ? r.expect : stack3(q -> q.expect), ""))     # observable x time (x sweep)
    if !isempty(r.moving)
        data["moving"] = (r.moving, "")
        data["f01_t"] = (r.f01_t, "ns")
        data["f01"] = (k.sweep === nothing ? r.f01 : stack3(q -> q.f01), "GHz")
    end
    if !isempty(r.saves)
        after(q) = [real(sum((size(S, 2) == 1 ? S * S' : S) .* transpose(O))) for O in q.ops, S in q.states]
        data["saved_t"] = (r.saves, "ns")
        data["saved_expect"] = (k.sweep === nothing ? after(r) : stack3(after), "")
        if k.rep["states"]
            S = cat((cat(q.states...; dims = 3) for q in rs)...; dims = 4)            # state matrix x operation x sweep
            data["saved_re"], data["saved_im"] = (real(S), ""), (imag(S), "")
        end
    end
    attrs = Dict{String,Any}("observe" => k.run["observe"])
    if k.sweep !== nothing
        unit = endswith(k.sweep["parameter"], "flux") || endswith(k.sweep["parameter"], "flux_amp") ? "Phi0" : "GHz"
        data["sweep"] = (xs, unit)
        attrs["sweep_parameter"] = k.sweep["parameter"]
    end
    out = write_result(results_path(k.c), case_provenance(k.c), data; attrs)
    println("transfer: $(length(xs)) run(s) of $(length(r.ts)) times -> ", out)
    k.sweep === nothing && k.run["observe"] == "elements" &&
        println("  at the end: ", join(("$l = $(round(p; digits = 4))" for (l, p) in zip(r.labels, r.expect[:, end])), ", "))
    return out
end

end # module Transfer
