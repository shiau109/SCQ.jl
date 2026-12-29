# Where the qubits of a chip should idle: for every set of candidate frequencies, what the drives of the others, the
# ZZ and the flux noise add to the error of one layer of single-qubit pulses, and whether each planned CZ is within
# reach. A sieve: it compares sets with each other from few numbers, and says why a set is bad.

module IdlePoints

using SCQ, LinearAlgebra

include("drive.jl")

const NEVER = Inf                                   # a set that must not be proposed

# ---------------------------------------------------------------------------
# The case
# ---------------------------------------------------------------------------

struct Gate
    moving::Symbol
    other::Symbol
    two_in::Symbol
    clear::Float64                                   # GHz to keep from every other qubit's lines while the gate plays
end

struct Coupled
    a::Symbol
    b::Symbol
    coupler::Symbol
    rep::Any
    biases::Vector{Float64}                          # standing volts to choose from; empty = where [at] puts it
end

function read_case(dir)
    c = open_case(dir; sections = ("qubits", "candidates", "crosstalk", "avoid", "gate", "pair", "layer", "report"), together = false)
    names = sort!(collect(keys(c.spec.reps)))
    q = section(c, "qubits"; required = string.(names))
    pulses = Dict{Symbol,Pulse}()
    for e in names
        c.spec.reps[e] isa Union{Charge,Duffing} && c.spec.reps[e].nlevels >= 3 ||
            throw(ArgumentError("[model] $e: a qubit here needs three levels or more, e.g. \"Charge(12, 4)\""))
        check_keys(q[string(e)], "[qubits] $e"; required = ("length",), optional = ("drag",))
        q[string(e)]["length"] > 0 || throw(ArgumentError("[qubits] $e: length must be positive"))
        pulses[e] = Pulse(Float64(q[string(e)]["length"]), Float64(get(q[string(e)], "drag", 0.5)))
    end

    x = section(c, "crosstalk"; required = ("default",), optional = ["$s>$t" for s in names, t in names if s != t])
    all(v -> v isa Real && v >= 0, values(x)) || throw(ArgumentError("[crosstalk]: ratios are numbers, 0 or more"))
    ratio = Dict((s, t) => Float64(get(x, "$s>$t", x["default"])) for s in names, t in names if s != t)

    l = merge(Dict("pi_share" => 8 / 44, "zz_time" => maximum(p.length for p in values(pulses)), "flux_noise" => 0.0),
              section(c, "layer"; optional = ("pi_share", "zz_time", "flux_noise")))
    0 <= l["pi_share"] <= 1 || throw(ArgumentError("[layer] pi_share lies between 0 and 1"))
    r = merge(Dict("best" => 5, "apart" => 0.010), section(c, "report"; optional = ("best", "apart")))

    avoid = Dict(e => Tuple{Float64,Float64}[] for e in names)
    for (e, v) in section(c, "avoid"; optional = string.(names))
        v isa AbstractVector && all(w -> w isa AbstractVector && length(w) == 2 && w[1] < w[2], v) ||
            throw(ArgumentError("[avoid] $e: a list of ranges in GHz, as in [[4.73, 4.75]]"))
        avoid[Symbol(e)] = [(Float64(w[1]), Float64(w[2])) for w in v]
    end

    gates = map(enumerate(table_array(c, "gate"; required = ("moving", "other"), optional = ("two_in", "clear")))) do (i, g)
        m, o = task_element(c, g["moving"], "[[gate]] $i moving"), task_element(c, g["other"], "[[gate]] $i other")
        two = Symbol(get(g, "two_in", g["moving"]))
        m != o && two in (m, o) || throw(ArgumentError("[[gate]] $i: moving and other must differ, and two_in be one of them"))
        Gate(m, o, two, Float64(get(g, "clear", 0.0)))
    end
    pairs = map(enumerate(table_array(c, "pair"; required = ("between", "coupler"), optional = ("model", "biases")))) do (i, p)
        length(p["between"]) == 2 || throw(ArgumentError("[[pair]] $i: between takes two qubits"))
        a, b = (task_element(c, e, "[[pair]] $i between") for e in p["between"])
        k = Symbol(p["coupler"])
        haskey(c.device.elements, k) || throw(ArgumentError("[[pair]] $i: the device has no element $k"))
        haskey(p, "biases") && length(flux_lines_reaching(c.device, k)) != 1 &&
            throw(ArgumentError("[[pair]] $i: $k is not reached by one flux line alone, so its biases say nothing"))
        Coupled(a, b, k, parse_spec(Dict(string(k) => get(p, "model", "Charge(12, 3)"))).reps[k],
                haskey(p, "biases") ? axis(p["biases"], "[[pair]] $i biases") : Float64[])
    end

    # the frequencies: where [at] puts every qubit, and the candidates of those that may move
    here = Dict(e => own_f01(c.device, c.op, c.spec, e) for e in names)
    w = section(c, "candidates"; optional = string.(names))
    isempty(w) && throw(ArgumentError("[candidates]: name at least one qubit that may move, with its frequencies"))
    f = Dict{Symbol,Vector{Float64}}()
    for e in names
        f[e] = haskey(w, string(e)) ? axis(w[string(e)], "[candidates] $e") : [here[e]]
        for x in f[e]
            park_flux(c.device, c.op, c.spec, e, x)              # refuses, by name, what the qubit cannot reach
        end
    end
    top = Dict(e => max(here[e], maximum(f[e])) for e in names)
    return (; c, names, pulses, ratio, layer = l, report = r, avoid, gates, pairs, here, f, top)
end

"""The flux that parks `e` at `f01`, nearest to where it stands. A frequency up to 1 MHz above the apex means the apex."""
function park_flux(dev, op, spec, e, f01)
    top = round(flux(resolve(dev, op), e))
    f = own_f01(dev, OpPoint(Dict{Symbol,Any}(e => Dict(:flux => top, :ng => ng(resolve(dev, op), e)))), spec, e)
    return f <= f01 <= f + 1e-3 ? top : flux_for(dev, op, e, f01)
end

"""f01 (GHz) of one qubit modelled alone."""
own_f01(dev, op, spec, e) = local_model(dev, e, resolve(dev, op), spec.reps[e]).E[2]

# ---------------------------------------------------------------------------
# One qubit, and two
# ---------------------------------------------------------------------------

"""A qubit parked at `f01`: its flux (Phi0), levels (GHz), ladder elements, anharmonicity and df01/dflux (GHz/Phi0)."""
function parked(k, e, f01)
    dev, op, rep = k.c.device, k.c.op, k.c.spec.reps[e]
    phi = f01 == k.here[e] ? flux(resolve(dev, op), e) : park_flux(dev, op, k.c.spec, e, f01)
    level(x) = local_model(dev, e, resolve(dev, OpPoint(Dict{Symbol,Any}(e => Dict(:flux => x, :ng => ng(resolve(dev, op), e))))), rep)
    m, d = level(phi), 1e-4
    up = [abs(m.Q[n, n+1]) for n in 1:length(m.E)-1]
    return (; f01 = m.E[2], flux = phi, E = m.E .- m.E[1], up = up ./ up[1], alpha = m.E[3] - 2m.E[2] + m.E[1],
            slope = (level(phi + d).E[2] - level(phi - d).E[2]) / 2d)
end

"""Extra error of a layer for `t` because `s` plays its pulse at the same time."""
driven(k, s, t, P, R) = disturbance(R.E, R.up, k.pulses[t], k.ratio[(s, t)], k.pulses[s], P.f01, P.alpha; pi_share = k.layer["pi_share"])

"""A quasi-static flux noise of `flux_noise` Phi0 (rms) as an error of one layer: a phase of that spread."""
noise(k, e, P) = (2pi * P.slope * k.layer["flux_noise"] * k.pulses[e].length)^2 / 6

"""
ZZ (GHz) of a coupled pair at coupler flux `phi`, the qubits moved so that their dressed f01 are `fa` and `fb` (`exact`)
or their bare ones; `nothing` where the levels have no name.
"""
function zz(k, p::Coupled, A, B, phi; exact = false)
    spec = ModelSpec(Dict{Symbol,Any}(p.a => k.c.spec.reps[p.a], p.b => k.c.spec.reps[p.b], p.coupler => p.rep))
    n(e) = ng(resolve(k.c.device, k.c.op), e)
    op = OpPoint(Dict{Symbol,Any}(e => Dict(:flux => x, :ng => n(e)) for (e, x) in ((p.a, A.flux), (p.b, B.flux), (p.coupler, phi))))
    try
        dev = exact ? first(anchor(k.c.device, op, spec, Dict(p.a => A.f01, p.b => B.f01))) : k.c.device
        return predict(dev, :zz, [p.a, p.b], op, spec)
    catch err
        err isa Union{AmbiguousLabel,NotATransmon} || rethrow()
        return nothing
    end
end

"""The fluxes of the coupler at its biases to choose from, with the volts (NaN: where `[at]` puts it)."""
function coupler_fluxes(k, p::Coupled)
    phi = flux(resolve(k.c.device, k.c.op), p.coupler)
    isempty(p.biases) && return [(phi, NaN)]
    l, M = only(flux_lines_reaching(k.c.device, p.coupler))
    return [(phi + nominal(M) * (v - get(k.c.op.settings, l, 0.0)), v) for v in p.biases]
end

"""
The coupler setting with the least |ZZ|: (zz, volts); (NaN, NaN) when no setting has an answer. `standing`: only the
bias that `[at]` gives.
"""
function least_zz(k, p, A, B; exact = false, standing = false)
    best = (NaN, NaN)
    here = [(flux(resolve(k.c.device, k.c.op), p.coupler), NaN)]
    for (phi, v) in (standing ? here : coupler_fluxes(k, p))
        z = zz(k, p, A, B, phi; exact)
        z !== nothing && (isnan(best[1]) || abs(z) < abs(best[1])) && (best = (z, v))
    end
    return best
end

"""An always-on ZZ (GHz) over the time a pair waits, as an error of the pair; a pair with no answer sits on a crossing."""
zz_error(k, z) = isnan(z) ? NEVER : 0.15 * (2pi * z * k.layer["zz_time"])^2

"""
    gate_point(k, g, M, O) -> (f01, way) or a sentence

Where the moving member's f01 stands during the CZ (GHz) and how far it goes from its idle: |11> meets the state with
two excitations in `two_in`. A transmon is tuned down from its apex, so the resonance must lie below its idle.
"""
function gate_point(k, g::Gate, M, O)
    miss(f) = (P = parked(k, g.moving, f); g.two_in == g.moving ? P.E[3] - P.E[2] - O.f01 : P.f01 - (O.E[3] - O.E[2]))
    miss(M.f01) >= 0 || return "$(g.moving) idles below the resonance with $(g.other)"
    lo, hi = max(M.f01 - 1.5, own_f01_least(k, g.moving)), M.f01
    miss(lo) <= 0 || return "$(g.moving) cannot go down to the resonance with $(g.other)"
    for _ in 1:30
        mid = (lo + hi) / 2
        miss(mid) > 0 ? (hi = mid) : (lo = mid)
    end
    return ((lo + hi) / 2, M.f01 - (lo + hi) / 2)
end

"""Is the moving member, during the gate with `O`, within `clear` of a line of the qubit parked as `S`?"""
function too_close(k, g, O, S)
    at_ = gate_point(k, g, parked(k, g.moving, k.top[g.moving]), O)
    return !(at_ isa String) && minimum(abs.(at_[1] .- (S.f01, S.E[3] - S.E[2]))) < g.clear
end

"""The lowest f01 a qubit can be tuned to, a little above half a flux quantum, where a symmetric one is no transmon."""
function own_f01_least(k, e)
    dev, op = k.c.device, k.c.op
    at_(x) = OpPoint(Dict{Symbol,Any}(e => Dict(:flux => x, :ng => ng(resolve(dev, op), e))))
    return own_f01(dev, at_(0.45), k.c.spec, e)
end

forbidden(k, e, f) = any(w -> w[1] <= f <= w[2], k.avoid[e])

# ---------------------------------------------------------------------------
# Every set
# ---------------------------------------------------------------------------

"""
    tables(k) -> (; P, one, two)

`P[e][i]`: qubit `e` at its candidate `i`. The cost of a set is a sum over its qubits (`one[e][i]`) and its pairs
(`two[(a, b)][i, j]`, a before b), so it is computed for pairs once and only added up for sets.
"""
function tables(k)
    P = Dict(e => [parked(k, e, f) for f in k.f[e]] for e in k.names)
    one = Dict(e => [forbidden(k, e, p.f01) ? NEVER : noise(k, e, p) for p in P[e]] for e in k.names)
    two = Dict((a, b) => zeros(length(P[a]), length(P[b])) for (n, a) in enumerate(k.names) for b in k.names[n+1:end])
    jobs = [(ab, i, j) for (ab, T) in two for i in axes(T, 1), j in axes(T, 2)]
    Threads.@threads :dynamic for n in eachindex(jobs)
        ((a, b), i, j) = jobs[n]
        A, B = P[a][i], P[b][j]
        x = driven(k, a, b, A, B).error + driven(k, b, a, B, A).error
        for p in k.pairs
            Set((p.a, p.b)) == Set((a, b)) && (x += zz_error(k, first(p.a == a ? least_zz(k, p, A, B) : least_zz(k, p, B, A))))
        end
        for g in k.gates
            # the gate stands where the OTHER member puts it, so its distance from a third qubit is a matter of these two
            for (O, o, S, s) in ((A, a, B, b), (B, b, A, a))
                o == g.other && s != g.moving && g.clear > 0 && too_close(k, g, O, S) && (x = NEVER)
            end
            Set((g.moving, g.other)) == Set((a, b)) || continue
            at_ = g.moving == a ? gate_point(k, g, A, B) : gate_point(k, g, B, A)
            (at_ isa String || forbidden(k, g.moving, at_[1])) && (x = NEVER)
        end
        two[(a, b)][i, j] = x
    end
    return (; P, one, two)
end

cost(k, T, s) = sum(T.one[e][s[n]] for (n, e) in enumerate(k.names)) +
                sum((T.two[(k.names[n], k.names[m])][s[n], s[m]] for n in eachindex(s) for m in n+1:length(s)); init = 0.0)

"""
    ranked(k, T; limit, starts) -> sets, best first

Every set when there are at most `limit`; more are searched from `starts` sets spread by a fixed sequence, one qubit at
a time until none improves.
"""
function ranked(k, T; limit = 2_000_000, starts = 400)
    n = [length(k.f[e]) for e in k.names]
    found = Dict{Vector{Int},Float64}()
    if prod(big.(n)) <= limit
        for s in Iterators.product((1:x for x in n)...)
            v = collect(s)
            x = cost(k, T, v)
            isfinite(x) && (found[v] = x)
        end
    else
        for s in 1:starts
            v = [1 + floor(Int, x * mod(s * sqrt(4q + 3), 1)) for (q, x) in enumerate(n)]
            while true
                old = copy(v)
                for q in eachindex(v)
                    xs = [cost(k, T, (v[q] = i; v)) for i in 1:n[q]]
                    v[q] = argmin(xs)
                    for i in 1:n[q]
                        isfinite(xs[i]) && (w = copy(v); w[q] = i; found[w] = xs[i])
                    end
                end
                v == old && break
            end
        end
    end
    return sort!(collect(found); by = last)
end

"""The best `best` sets that differ from each other by more than `apart` GHz in some qubit."""
function distinct(k, sets)
    out = eltype(sets)[]
    far(s, t) = any(abs(k.f[e][s[n]] - k.f[e][t[n]]) > k.report["apart"] for (n, e) in enumerate(k.names))
    for s in sets
        length(out) < k.report["best"] || break
        all(t -> far(first(s), first(t)), out) && push!(out, s)
    end
    return out
end

# ---------------------------------------------------------------------------
# One set, in full
# ---------------------------------------------------------------------------

"""
    account(k, P; standing = false) -> (; total, qubit, terms, gates, zz)

What the set `P` (qubit => `parked`) is made of. `terms`: every contribution, largest first, with its cause; `qubit`:
their sum on each qubit (a ZZ counts half on both). ZZ is computed again with the pair moved onto its frequencies,
at the best of the coupler's biases or at its `standing` one.
"""
function account(k, P; standing = false)
    terms = NamedTuple[]
    for t in k.names, s in k.names
        s == t && continue
        d = driven(k, s, t, P[s], P[t])
        far = P[s].f01 .- (P[t].f01, P[t].E[3] - P[t].E[2], P[t].E[3] / 2)      # 0-1, 1-2, two photons to 2
        i = abs(far[1]) <= abs(far[2]) ? 1 : 2
        2abs(far[3]) < abs(far[i]) && (i = 3)                                 # second order: named only when much nearer
        off, what = abs(far[i]), ("0-1", "1-2", "0-2 by two photons")[i]
        push!(terms, (error = d.error, on = [t], kind = "drive", why = "$s's drive on $t: $(round(1e3off; digits = 1)) MHz from its $what", leak = d.leak))
    end
    for e in k.names
        x = noise(k, e, P[e])
        x > 0 && push!(terms, (error = x, on = [e], kind = "flux noise", why = "$e at $(round(P[e].slope; digits = 2)) GHz/Phi0", leak = 0.0))
    end
    zzs = map(k.pairs) do p
        z, v = least_zz(k, p, P[p.a], P[p.b]; exact = true, standing)
        push!(terms, (error = zz_error(k, z), on = [p.a, p.b], kind = "ZZ", leak = 0.0, why = isnan(z) ? "$(p.a) and $(p.b) on a crossing" :
              "$(p.a)-$(p.b) $(round(1e6z; digits = 1)) kHz" * (isnan(v) ? "" : " with $(p.coupler) at $(round(v; digits = 4)) V")))
        (; pair = "$(p.a)-$(p.b)", zz = z, bias = v)
    end
    gates = map(k.gates) do g
        at_ = gate_point(k, g, P[g.moving], P[g.other])
        at_ isa String && return (; gate = "$(g.moving)-$(g.other)", f = NaN, way = NaN, note = at_)
        f, way = at_
        lines = [(e, what, x) for e in k.names if !(e in (g.moving, g.other)) for (what, x) in (("0-1", P[e].f01), ("1-2", P[e].E[3] - P[e].E[2]))]
        passes = [e for (e, what, x) in lines if what == "0-1" && f < x < P[g.moving].f01]
        close_ = [(abs(x - f), e, what) for (e, what, x) in lines]
        note = (isempty(passes) ? "" : "passes $(join(passes, ", "))") *
               (isempty(close_) ? "" : (isempty(passes) ? "" : "; ") * "stands $(round(1e3minimum(first, close_); digits = 1)) MHz from " *
                (c = close_[argmin(first.(close_))]; "$(c[2])'s $(c[3])")) * (forbidden(k, g.moving, f) ? "; INSIDE a range to avoid" : "") *
               (any(c -> c[1] < g.clear, close_) ? "; TOO CLOSE" : "")
        (; gate = "$(g.moving)-$(g.other)", f, way, note)
    end
    sort!(terms; by = t -> -t.error)
    qubit = Dict(e => sum((t.error / length(t.on) for t in terms if e in t.on); init = 0.0) for e in k.names)
    blocked = any(g -> isnan(g.f) || occursin("INSIDE", g.note) || occursin("TOO CLOSE", g.note), gates) || any(e -> forbidden(k, e, P[e].f01), k.names)
    return (; total = sum(t.error for t in terms), qubit, terms, gates, zz = zzs, blocked)
end

"""
The standing volts that put the qubits at their fluxes, crosstalk between their lines included and every other line
left where `[at]` has it; `nothing` when their lines do not determine them.
"""
function volts(k, P)
    dev, now_ = k.c.device, resolve(k.c.device, k.c.op)
    lines = sort!(unique(l for e in k.names for (l, _) in flux_lines_reaching(dev, e)))
    length(lines) == length(k.names) || return nothing
    M = [haskey(dev.controls[l].M, e) ? nominal(dev.controls[l].M[e]) : 0.0 for e in k.names, l in lines]
    rank(M) == length(lines) || return nothing
    v = M \ [P[e].flux - flux(now_, e) for e in k.names]
    return Dict(l => get(k.c.op.settings, l, 0.0) + x for (l, x) in zip(lines, v))
end

function show_set(k, title, P, a)
    pct(x) = string(round(100x; sigdigits = 3), " %")
    println("  ", title, ": ", join(["$e $(round(P[e].f01; digits = 4))" for e in k.names], ", "), " GHz")
    println("    adds ", pct(a.total), " to a layer", a.blocked ? "  (NOT USABLE: see below)" : "", ": ", join(["$e $(pct(a.qubit[e]))" for e in k.names], ", "))
    for t in first(a.terms, 4)
        t.error > 0.02 * a.total && println("      ", lpad(pct(t.error), 9), "  ", t.why)
    end
    for (p, z) in zip(k.pairs, a.zz)
        println("      ZZ ", z.pair, isnan(z.zz) ? ": on a crossing" : ": $(round(1e6z.zz; digits = 1)) kHz" * (isnan(z.bias) ? "" : " with $(p.coupler) at $(round(z.bias; digits = 4)) V"))
    end
    for g in a.gates
        println("      CZ ", g.gate, isnan(g.f) ? ": NOT POSSIBLE, $(g.note)" : ": $(round(Int, 1e3g.way)) MHz down to $(round(g.f; digits = 4)) GHz" * (isempty(g.note) ? "" : "; $(g.note)"))
    end
end

function run_case(dir)
    k = read_case(dir)
    for m in k.c.moved
        println("  anchor: ", m.element, " f01 was off by ", round(1e3 * m.missed; digits = 3), " MHz")
    end
    n = prod(big(length(k.f[e])) for e in k.names)
    println("idle_points: ", n, " sets of ", join(["$e ($(length(k.f[e])))" for e in k.names if length(k.f[e]) > 1], ", "))
    k.layer["flux_noise"] == 0 && println("  NOTE: no [layer] flux_noise, so leaving an apex costs nothing here")
    T = tables(k)
    now_ = Dict(e => parked(k, e, k.here[e]) for e in k.names)
    here = account(k, now_; standing = true)
    show_set(k, "now", now_, here)
    sets = ranked(k, T)
    isempty(sets) && println("  no set is usable: every one puts a qubit in a range to avoid, on a crossing, or a CZ out of reach")
    chosen = distinct(k, sets)
    P = [Dict(e => T.P[e][first(s)[i]] for (i, e) in enumerate(k.names)) for s in chosen]
    A = [account(k, p) for p in P]
    order = sortperm([a.total for a in A])                       # the exact ZZ may change the order
    P, A = P[order], A[order]
    for (i, (p, a)) in enumerate(zip(P, A))
        show_set(k, "set $i", p, a)
    end

    all_, acc = [now_; P], [here; A]
    data = Dict{String,Any}(
        "qubits" => (string.(k.names), ""), "set" => (["now"; ["set $i" for i in eachindex(P)]], ""),
        "f01" => ([p[e].f01 for e in k.names, p in all_], "GHz"), "alpha" => ([p[e].alpha for e in k.names, p in all_], "GHz"),
        "slope" => ([p[e].slope for e in k.names, p in all_], "GHz/Phi0"),
        "total" => ([a.total for a in acc], ""), "error" => ([a.qubit[e] for e in k.names, a in acc], ""),
        "usable" => ([a.blocked ? 0 : 1 for a in acc], ""), "sets_tried" => (Int(min(n, typemax(Int))), ""), "sets_usable" => (length(sets), ""))
    v = [volts(k, p) for p in all_]
    if !any(isnothing, v)
        ls = sort!(collect(keys(v[1])))
        data["lines"], data["bias"] = (string.(ls), ""), ([x[l] for l in ls, x in v], "V")
    end
    m = 8                                                        # the largest contributions of each set, as text beside numbers
    data["cause"] = ([i <= length(a.terms) ? a.terms[i].why : "" for i in 1:m, a in acc], "")
    data["cause_error"] = ([i <= length(a.terms) ? a.terms[i].error : 0.0 for i in 1:m, a in acc], "")
    if !isempty(k.pairs)
        data["pairs"] = (["$(p.a)-$(p.b)" for p in k.pairs], "")
        data["zz"] = ([a.zz[i].zz for i in eachindex(k.pairs), a in acc], "GHz")
        data["coupler_bias"] = ([a.zz[i].bias for i in eachindex(k.pairs), a in acc], "V")
    end
    if !isempty(k.gates)
        data["gates"] = (["$(g.moving)-$(g.other)" for g in k.gates], "")
        data["gate_f01"] = ([a.gates[i].f for i in eachindex(k.gates), a in acc], "GHz")
        data["gate_way"] = ([a.gates[i].way for i in eachindex(k.gates), a in acc], "GHz")
        data["gate_note"] = ([a.gates[i].note for i in eachindex(k.gates), a in acc], "")
    end
    # the least cost with one qubit held at each of its candidates, the others free: how sharp the choice is
    for (i, e) in enumerate(k.names)
        length(k.f[e]) > 1 || continue
        x = fill(NaN, length(k.f[e]))
        for (s, y) in sets
            (isnan(x[s[i]]) || y < x[s[i]]) && (x[s[i]] = y)
        end
        data["held_$(e)_f01"], data["held_$(e)_total"] = (k.f[e], "GHz"), (x, "")
    end
    out = write_result(results_path(k.c), case_provenance(k.c), data)
    println("  -> ", out)
    return out
end

end # module IdlePoints
