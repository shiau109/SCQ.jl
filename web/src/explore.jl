# Looking at a twin without starting a simulation: how well a version describes its records, and what the
# model says when a bias or a parameter is moved. Both are fast enough for this process; everything goes
# through the package's own `predict`, and the sweep is the one of the study bias_sweep.

const I = SCQ.Inference
_sweep() = study("bias_sweep").mod

# ---------------------------------------------------------------------------
# A twin
# ---------------------------------------------------------------------------

_finite(x) = x isa Real && !isfinite(x) ? nothing : x

"""What a belief says, for the page: value and sigma, or a range."""
function _belief(p)
    p === nothing && return Dict{String,Any}()
    b = p.belief
    return b isa Interval ? Dict{String,Any}("range" => [b.lo, b.hi]) : Dict{String,Any}("value" => nominal(b), "sigma" => spread(b))
end

"""Every parameter of a device as `(component, sort, type, key, Param)`, in the order of the page."""
function _all_params(d::Device)
    out = []
    for e in element_names(d), k in sort!(collect(keys(d.elements[e].params)))
        push!(out, (e, "element", d.elements[e].type, (e, k), d.elements[e].params[k]))
    end
    for c in coupling_names(d), k in sort!(collect(keys(d.couplings[c].params)))
        push!(out, (c, "coupling", join(d.couplings[c].between, " - "), (c, k), d.couplings[c].params[k]))
    end
    for l in control_names(d)
        d.controls[l] isa SCQ.Devices.FluxLine || continue
        for e in sort!(collect(keys(d.controls[l].M)))
            push!(out, (l, "line", "flux line", (l, :M, e), d.controls[l].M[e]))
        end
    end
    return out
end

const COMPARED = Dict{Any,Any}()          # comparing a few hundred records takes a second; a version never changes
const COMPARED_LOCK = ReentrantLock()

function _compared(tw::Twin, version)
    key = (tw.root, version, [(f, mtime(f)) for f in record_files(tw)])
    return lock(COMPARED_LOCK) do
        get!(() -> compare_records(tw, version), COMPARED, key)
    end
end

_question(r) = join((r.observable, r.target...), " ")

function _record_row(c, i)
    r = c.record
    return Dict{String,Any}("i" => i, "question" => _question(r), "value" => r.value, "sigma" => r.sigma, "at" => SCQ.op_to_toml(r.at),
        "predicted" => _finite(c.predicted), "spread" => _finite(c.spread), "pull" => _finite(c.pull), "verdict" => string(c.verdict),
        "stage" => c.stage, "fitted" => c.fitted, "problem" => c.problem, "unit" => SCQ.Params.CANONICAL_UNIT[SCQ.Records.OBSERVABLE_KIND[r.observable]],
        "cooldown" => r.cooldown, "file" => get(r.source, "file", ""), "run" => get(r.source, "run_id", get(r.source, "run", "")))
end

"""Everything the page of a twin shows for one version."""
function twin_view(tw::Twin, version)
    d, design, stages = device(tw; version), device(tw; version = "design"), version_stages(tw, version)
    fitted = Dict{Any,Int}()
    for (i, s) in enumerate(stages), n in s.free
        base = first(split(n, "@"))
        base in s.locals || (fitted[Tuple(Symbol.(split(base, ".")))] = i)
    end
    params = map(_all_params(d)) do (c, sort, type, key, p)
        q = I._getparam(design, key)
        moved = haskey(fitted, key) && q !== nothing && q.belief isa Gaussian && spread(q) > 0 && hasnominal(p) ? (nominal(p) - nominal(q)) / spread(q) : nothing
        merge(_belief(p), Dict{String,Any}("of" => string(c), "sort" => sort, "type" => type, "key" => join(key, "."), "name" => join(key[2:end], "."),
            "unit" => SCQ.Params.CANONICAL_UNIT[p.kind], "source" => p.source, "design" => _belief(q), "moved" => moved, "fit" => get(fitted, key, 0)))
    end
    history = map(["design"; versions(tw)]) do v
        v == "design" && return Dict{String,Any}("id" => v, "created" => "", "parent" => "", "notes" => "", "method" => "")
        t = version_info(tw, v)
        Dict{String,Any}("id" => v, "created" => get(t, "created", ""), "parent" => t["parent"], "notes" => get(t, "notes", ""), "method" => t["method"])
    end
    return Dict("path" => tw.root, "chip" => d.chip, "version" => version, "head" => head(tw), "sample" => _sample(tw.root), "versions" => history, "parameters" => params,
        "stages" => [Dict("version" => s.version, "name" => s.name, "model" => spec_string(s.spec), "free" => s.free, "locals" => s.locals,
                          "chi2_red" => _finite(s.chi2_red), "n_records" => s.n_records) for s in stages],
        "records" => [_record_row(c, i) for (i, c) in enumerate(_compared(tw, version))],
        "subjects" => [Dict("id" => s.id, "elements" => string.(s.elements), "stage" => s.stage) for s in subjects(d, stages)])
end

# ---------------------------------------------------------------------------
# What can be explored
# ---------------------------------------------------------------------------

_is_transmon(d, e) = element(d, e).type != "resonator"

"""The direct coupling of two elements (GHz), or `nothing`."""
function _g(d, a, b)
    hit = [c for c in values(d.couplings) if Set(c.between) == Set((a, b))]
    return length(hit) == 1 && hasparam(d, hit[1].name, :g) && hasnominal(param(d, hit[1].name, :g)) ? nominal(d, hit[1].name, :g) : nothing
end

"""The transmons that couple two others: in a triangle, the corner whose two couplings are both the stronger ones."""
function _couplers(d)
    ts, coupler = [e for e in element_names(d) if _is_transmon(d, e)], Set{Symbol}()
    for x in ts, a in ts, b in ts
        (a < b && x != a && x != b) || continue
        gx, gy, g = _g(d, a, x), _g(d, b, x), _g(d, a, b)
        gx !== nothing && gy !== nothing && g !== nothing && abs(g) < min(abs(gx), abs(gy)) && push!(coupler, x)
    end
    return coupler
end

"""Pairs of transmons worth a question: no couplers, coupled directly or through a coupler or a resonator."""
function _pairs(d, coupler)
    ts = [e for e in element_names(d) if _is_transmon(d, e) && !(e in coupler)]
    between = [e for e in element_names(d) if e in coupler || !_is_transmon(d, e)]
    linked(a, b) = _g(d, a, b) !== nothing || any(x -> _g(d, a, x) !== nothing && _g(d, b, x) !== nothing, between)
    return [(a, b) for a in ts for b in ts if a < b && linked(a, b)]
end

"""
    subjects(device, stages) -> Vector of (id, targets, elements, spec, stage)

Every qubit, every pair, then every coupler, each with the model of the first fit that holds it (`stage`, 0 when
there is none).
"""
function subjects(d::Device, stages)
    function one(targets)
        # one transmon: a fit of its own parameters, not that of a pair it also appears in
        ok(s) = all(t -> haskey(s.spec.reps, t), targets) &&
                (length(targets) == 2 || count(e -> haskey(d.elements, e) && _is_transmon(d, e), keys(s.spec.reps)) == 1)
        i = something(findfirst(ok, stages), 0)
        spec = i > 0 ? stages[i].spec : usual_spec(d, targets)
        return (id = join(targets, " "), targets, elements = sort!(collect(keys(spec.reps))), spec, stage = i)
    end
    c = _couplers(d)
    qubits = [e for e in element_names(d) if _is_transmon(d, e) && !(e in c)]
    return [[one([e]) for e in qubits]; [one([a, b]) for (a, b) in _pairs(d, c)]; [one([e]) for e in sort!(collect(c))]]
end

"""The device of a request: a version of a twin, or one of the devices of this repository."""
function _explored(req, twins)
    if get(req, "kind", "") == "twin"
        req["path"] in twins || throw(ArgumentError("$(req["path"]) is not one of the twins of this server"))
        tw = open_twin(req["path"])
        return device(tw; version = req["version"]), version_stages(tw, req["version"]), tw
    end
    name = String(get(req, "name", ""))
    name in readdir(DEVICES_DIR) && isdir(joinpath(DEVICES_DIR, name)) || throw(ArgumentError("no device $(repr(name)) in this repository"))
    return device(open_twin(joinpath(DEVICES_DIR, name))), [], nothing
end

function _subject(d, stages, id)
    s = [x for x in subjects(d, stages) if x.id == id]
    isempty(s) && throw(ArgumentError("nothing called $(repr(id)) to explore in $(d.chip)"))
    return only(s)
end

"""The records that a subject's model was made for, with their place in `_compared`."""
function _own_records(tw, version, s)
    tw === nothing && return []
    return [(i, c) for (i, c) in enumerate(_compared(tw, version)) if c.verdict != :none && c.stage == s.stage && issubset(c.record.target, s.elements)]
end

"""The flux lines that reach any of `elements`, that of the last target's coupler first for a pair."""
function _lines(d, s)
    ls = [l for l in control_names(d) if d.controls[l] isa SCQ.Devices.FluxLine && any(e -> haskey(d.controls[l].M, e), s.elements)]
    between = setdiff(s.elements, s.targets)
    rank(l) = (m = _main(d.controls[l]); length(s.targets) == 2 && m in between ? 0 : m in s.targets ? 1 : 2)
    return sort(ls; by = l -> (rank(l), l))
end

"""The bias (V) at which the line's own element has flux -1/2 and 1/2, or `nothing` when its offset is not known."""
function _half_period(d, l)
    e = _main(d.controls[l])
    hasparam(d, e, :flux_offset) && hasnominal(param(d, e, :flux_offset)) && hasnominal(d.controls[l].M[e]) || return nothing
    M, o = nominal(d.controls[l].M[e]), nominal(d, e, :flux_offset)
    M == 0 && return nothing
    return minmax((-0.5 - o) / M, (0.5 - o) / M)
end

_v(op, l) = Float64(get(op.settings, l, 0.0))

"""What the page needs to explore one subject: its axes, where to start, what to ask and what can be moved."""
function explore_start(req, id, twins)
    d, stages, tw = _explored(req, twins)
    s = _subject(d, stages, id)
    s.stage > 0 && (d = stage_device(d, stages[s.stage]))
    own = _own_records(tw, get(req, "version", ""), s)
    # start where the chip was parked: the bias a line had in most of the twin's records
    everywhere = tw === nothing ? Record[] : [c.record for c in _compared(tw, req["version"])]
    function parked(l)
        n = Dict{Float64,Int}()
        foreach(r -> n[_v(r.at, l)] = get(n, _v(r.at, l), 0) + 1, everywhere)
        return isempty(n) ? 0.0 : argmax(v -> (n[v], v), keys(n))
    end
    asks = length(s.targets) == 1 ? [["f01 $(s.targets[1])", "alpha $(s.targets[1])"]; [q for r in s.elements if !_is_transmon(d, r) for q in ("chi $(s.targets[1]) $r", "f_r $r")]] :
           [["zz $id"]; _g(d, s.targets...) === nothing ? String[] : ["g01 $id"]; ["f01 $e" for e in s.targets]; ["f01 $e" for e in setdiff(s.elements, s.targets) if _is_transmon(d, e)]]
    measured = [q for q in asks if any(c -> _question(c.record) == q, last.(own))]
    lines = map(_lines(d, s)) do l
        # the window of the first quantity that was measured against this line; another may span ten times as much
        spans = [[_v(c.record.at, l) for (_, c) in own if _question(c.record) == q] for q in measured]
        i = findfirst(v -> maximum(v) - minimum(v) > 1e-3, spans)
        seen = i === nothing ? Float64[] : spans[i]
        full = _half_period(d, l)
        lo, hi = isempty(seen) ? (0.0, 0.0) : extrema(seen)
        near = hi - lo > 1e-3 ? [lo - 0.15 * (hi - lo), hi + 0.15 * (hi - lo)] : nothing
        Dict("name" => string(l), "of" => string(_main(d.controls[l])), "at" => parked(l), "measured" => near, "full" => full === nothing ? nothing : collect(full))
    end
    ngs = map([e for e in s.elements if hasparam(d, e, :ng)]) do e
        b = param(d, e, :ng).belief
        Dict("name" => string(e), "at" => b isa Interval ? (b.lo + b.hi) / 2 : nominal(b), "known" => !(b isa Interval))
    end
    concerns(key) = haskey(d.couplings, key[1]) ? all(in(s.elements), d.couplings[key[1]].between) : length(key) == 3 ? key[3] in s.elements : key[1] in s.elements
    movable = [begin
        x, sd = nominal(p), spread(p)
        half = key[end] == :flux_offset ? max(0.05, 5sd) : max(5sd, 0.1abs(x), 1e-3)
        lo, hi = key[end] == :d ? (0.0, 0.9) : (x - half, x + half)
        key[end] in (:Ec, :Ej, :Ej_max, :f) && (lo = max(lo, 0.02x))
        Dict("key" => join(key, "."), "value" => x, "sigma" => sd, "unit" => SCQ.Params.CANONICAL_UNIT[p.kind], "min" => lo, "max" => hi)
    end for (_, _, _, key, p) in _all_params(d) if hasnominal(p) && concerns(key) && !(key[end] in (:T1, :Tphi, :ng, :kappa_int, :kappa_ext))]
    return Dict("id" => id, "targets" => string.(s.targets), "elements" => string.(s.elements), "model" => Dict(string(k) => string(v) for (k, v) in s.spec.reps),
        "fit" => s.stage == 0 ? nothing : Dict("name" => stages[s.stage].name, "version" => stages[s.stage].version, "locals" => stages[s.stage].locals),
        "lines" => lines, "ng" => ngs, "asks" => asks, "measured" => measured, "movable" => movable, "n_records" => length(own))
end

"""The device and the operating point of an exploration, before and after its changes."""
function _moved(req, twins)
    d, stages, tw = _explored(req["device"], twins)
    s = _subject(d, stages, req["subject"])
    base = s.stage > 0 ? stage_device(d, stages[s.stage]) : d
    changes = get(req, "changes", Dict{String,Any}())
    allowed = Set(join(k, ".") for (_, _, _, k, _) in _all_params(d))
    for (k, v) in changes
        k in allowed && v isa Real || throw(ArgumentError("no parameter $k to change"))
    end
    now = I._put(base, collect(keys(changes)), Float64.(values(changes)))
    op = OpPoint(get(req, "at", Dict{String,Any}()))
    return (; d, stages, tw, s, base, now, op, changed = !isempty(changes))
end

"""
One look: every question along the axis and at the present point, the same without the changes when there are any, the
uncertainty the version gives, and the records with what the changed device says about each.
"""
function explore(req, twins)
    (; d, stages, tw, s, base, now, op, changed) = _moved(req, twins)
    B = _sweep()
    questions = [(w = split(q); (Symbol(w[1]), Symbol.(w[2:end]))) for q in req["asks"]]
    for (o, t) in questions
        o in PREDICTABLE && all(in(s.elements), t) || throw(ArgumentError("cannot ask for $o $(join(t, " ")) here"))
    end
    a = req["axis"]
    what = (haskey(a, "line") ? :line : :ng, Symbol(get(a, "line", get(a, "ng", ""))))
    n = clamp(Int(get(a, "points", 121)), 2, 401)
    xs = collect(range(Float64(a["min"]), Float64(a["max"]); length = n))
    rows(m) = [[_finite(x) for x in m[i, :]] for i in axes(m, 1)]
    out = Dict{String,Any}("x" => xs, "asks" => B.label.(questions), "units" => B.unit_of.(questions),
        "curves" => rows(B.sweep_bias(now, op, s.spec, what, xs, questions)), "here" => _finite.(B.ask_all(now, op, s.spec, questions)))
    if changed
        out["before"], out["here_before"] = rows(B.sweep_bias(base, op, s.spec, what, xs, questions)), _finite.(B.ask_all(base, op, s.spec, questions))
    elseif tw !== nothing && s.stage > 0
        see(x) = B.ask_all(x, op, s.spec, questions)
        out["spread"] = all(isfinite, see(base)) ? linear_spread(see, tw, req["device"]["version"]; elements = s.elements, stage = s.stage) : nothing
    end
    asked = Set(req["asks"])
    own = [(i, c) for (i, c) in _own_records(tw, get(req["device"], "version", ""), s) if _question(c.record) in asked]
    out["records"] = map(own) do (i, c)
        r = _record_row(c, i)
        changed || return merge(r, Dict("now" => r["predicted"]))
        q = try
            here = I._over_ng(now, s.spec, c.record.at)
            sum(predict(x, c.record.observable, c.record.target, c.record.at, s.spec) for x in here) / length(here)
        catch err
            err isa Union{AmbiguousLabel,SCQ.NotATransmon} || rethrow()
            NaN
        end
        merge(r, Dict("now" => _finite(q)))
    end
    return out
end

"""An exploration as a request for a simulation: the study bias_sweep, with the device as it was moved."""
function explore_case(req, twins)
    m = _moved(req, twins)
    a, io = req["axis"], IOBuffer()
    println(io, "# From the exploration of $(m.d.chip): $(req["subject"]).\n[model]")
    foreach(e -> println(io, e, " = \"", m.s.spec.reps[e], "\""), m.s.elements)
    at = SCQ.op_to_toml(m.op)
    if !isempty(at)
        println(io, "\n[at]")
        for k in sort!(collect(keys(at)))
            println(io, k, " = ", at[k] isa AbstractDict ? "{ " * join(("$q = $x" for (q, x) in at[k]), ", ") * " }" : at[k])
        end
    end
    key = haskey(a, "line") ? "line" : "ng"
    println(io, "\n[sweep]\n$key = \"$(a[key])\"\nvalues = { min = $(Float64(a["min"])), max = $(Float64(a["max"])), length = $(Int(get(a, "points", 121))) }",
            "\n\n[observe]\nlist = [", join(repr.(String.(req["asks"])), ", "), "]")
    plain = !m.changed && (m.s.stage == 0 || isempty(m.stages[m.s.stage].locals))
    dev = req["device"]
    twin = get(dev, "kind", "") == "twin"
    out = twin && plain ? Dict{String,Any}("kind" => "twin", "path" => dev["path"], "version" => dev["version"]) :
          Dict{String,Any}("kind" => "text", "text" => device_text(m.now), "from" => twin ? "$(dev["path"]) $(dev["version"])" : "devices/$(dev["name"])")
    twin && (out["names"] = Dict("twin" => dev["path"]))
    return Dict("study" => "bias_sweep", "task" => String(take!(io)), "device" => out, "summary" => summary(m.now, m.op), "sample" => twin ? _sample(dev["path"]) : nothing)
end
