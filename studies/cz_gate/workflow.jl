# Where a flux-activated CZ sits, and how good the pulses are there: one member of a pair is pulsed
# until |11> meets |2,0>, a coupler is pulsed to switch the exchange on, and after one full swing |11>
# is back with a phase of pi. Amplitudes are volts of pulse on top of the standing bias, as an
# experiment sweeps them.

module CZGate

using SCQ, LinearAlgebra

const LOST = Union{AmbiguousLabel,NotATransmon}     # the model has no answer at this point

# ---------------------------------------------------------------------------
# The pair
# ---------------------------------------------------------------------------

"""The flux line that pulses `e`: the one the task names, else the only one that reaches it."""
function line_of(d, e, named)
    lines = first.(flux_lines_reaching(d, e))
    named === nothing || (Symbol(named) in lines ? (return Symbol(named)) :
                          throw(ArgumentError("[gate] $named does not reach $e; lines that do: $(join(lines, ", "))")))
    length(lines) == 1 || throw(ArgumentError("[gate] $e is reached by $(length(lines)) flux lines; say which one pulses it"))
    return lines[1]
end

"""The chip with both pulses at a fraction of their height: `q` and `c` volts on the two lines."""
pulsed(k, dev, q, c) = diagonalize(assemble(dev, OpPoint(merge(k.op.settings, Dict{Symbol,Any}(
    k.qline => get(k.op.settings, k.qline, 0.0) + q, k.cline => get(k.op.settings, k.cline, 0.0) + c))), k.spec))

"""The levels of the two states that swap."""
both(k) = Dict(k.moving => 1, k.other => 1)
away(k) = Dict(k.two => 2)

# ---------------------------------------------------------------------------
# A square pulse: the resonance and the coupler amplitude for one full swing
# ---------------------------------------------------------------------------

"""The splitting (GHz) of the two eigenstates that share |11> and |2,0> when the pulses are up."""
function splitting(k, dev, q, c)
    sp = pulsed(k, dev, q, c)
    w = abs2.(sp.V[bare_index(sp.sys, both(k)), :]) .+ abs2.(sp.V[bare_index(sp.sys, away(k)), :])
    i, j = partialsortperm(w, 1:2; rev = true)
    return abs(sp.E[i] - sp.E[j])
end

"""Bare detuning (GHz) of |2,0> from |11> with the moving member at `q` volts."""
function detuning(k, dev, q)
    sys = pulsed(k, dev, q, 0.0).sys
    E(e, n) = sys.locals[e].E[n+1]
    third = k.two == k.moving ? k.other : k.moving
    return E(k.two, 2) - E(k.two, 1) - E(third, 1)
end

"""The moving member's amplitude where the bare levels cross, nearest to its idle on the side given by `window`."""
function crossing(k, dev)
    xs = range(k.window...; length = 60)
    f = [detuning(k, dev, x) for x in xs]
    i = findfirst(i -> f[i] * f[i+1] <= 0, 1:59)
    i === nothing && return nothing
    a, b, fa = xs[i], xs[i+1], f[i]
    for _ in 1:40
        m = (a + b) / 2
        fm = detuning(k, dev, m)
        fa * fm <= 0 ? (b = m) : ((a, fa) = (m, fm))
    end
    x = (a + b) / 2
    slope = (detuning(k, dev, x + 1e-4) - detuning(k, dev, x - 1e-4)) / 2e-4
    return (x, abs(0.06 / slope))             # and the amplitude that moves it by 60 MHz
end

"""The least splitting at coupler amplitude `c`, searched within `reach` of `near`: (amplitude, splitting)."""
function resonance(k, dev, c, near, reach)
    xs = range(near - reach, near + reach; length = 25)
    ys = [splitting(k, dev, x, c) for x in xs]
    i = argmin(ys)
    a, b = xs[max(i - 1, 1)], xs[min(i + 1, 25)]
    for _ in 1:18
        m1, m2 = a + (b - a) / 3, b - (b - a) / 3
        splitting(k, dev, m1, c) < splitting(k, dev, m2, c) ? (b = m2) : (a = m1)
    end
    x = (a + b) / 2
    return x, splitting(k, dev, x, c)
end

"""
Follow the resonance while the coupler goes along `cs`, until one full swing takes `T` ns (splitting
1/T): `(q, c, q_off)`, `q_off` being the resonance without the coupler. A sentence that says why, when
there is no such point.
"""
function full_swing(k, dev, cs, T)
    try
        x = crossing(k, dev)
        x === nothing && return "|11> and |2,0> do not cross between $(k.window[1]) and $(k.window[2]) V on $(k.qline) ([search] moving)"
        q0, reach = x
        q, before, most = q0, nothing, 0.0
        for c in cs
            q, g = resonance(k, dev, c, q, reach)
            if g >= 1 / T
                before === nothing && return "the splitting is already $(round(1e3g; digits = 2)) MHz where [search] coupler starts, " *
                    "above the $(round(1e3 / T; digits = 2)) MHz of one swing in $T ns; start further from the crossing"
                a, b = before[2], c
                for _ in 1:20
                    m = (a + b) / 2
                    q, g = resonance(k, dev, m, q, reach / 4)
                    g >= 1 / T ? (b = m) : (a = m)
                end
                return q, (a + b) / 2, q0
            end
            before, most = (q, c), max(most, g)
        end
        return "the splitting stays below $(round(1e3most; digits = 2)) MHz along [search] coupler; one swing in $T ns needs $(round(1e3 / T; digits = 2)) MHz"
    catch err
        err isa LOST || rethrow()
        return "the model has no answer along the way: $(sprint(showerror, err))"
    end
end

"""|11> back in |11> after a square pulse of `T` ns."""
function returned(k, dev, idle11, q, c, T)
    sp = pulsed(k, dev, q, c)
    return abs2(sum(abs2.(sp.V' * idle11) .* cis.(-2pi .* sp.E .* T)))
end

# ---------------------------------------------------------------------------
# The real pulses: raised-cosine edges
# ---------------------------------------------------------------------------

"""Height of the pulse at `t`, 0 to 1."""
height(t, T, edge) = t < edge ? (1 - cos(pi * t / edge)) / 2 : t > T - edge ? (1 - cos(pi * (T - t) / edge)) / 2 : 1.0

include("lines.jl")
include("clifford.jl")
include("circuits.jl")
include("measured.jl")

"""
    pulse_pair(k, dev, idle, q, c; dt) -> (; phase, kept, own_moving, own_other, kept_moving, kept_other)

One gate: both pulses, `k.length` ns with raised-cosine edges, as the lines of `[lines]` deliver them, and the
counter pulse of `[counter]` behind it. `phase`: the conditional phase; `kept`: |11> that is |11> again; `own_*`:
each member's own phase against its idle frame, which a virtual Z takes back; `kept_*`: a single excitation that
stayed. The levels of one element are not mixed by its moving flux, as in `SCQ.Dynamics`.
"""
function pulse_pair(k, dev, idle, q, c; dt = 0.5)
    r = one_gate(k, dev, idle, q, c; dt)
    return gate_numbers(r.angle, r.kept)
end

"""`pulse_pair` on a grid; NaN where a state has no name."""
function map_pulses(k, dev, idle, qs, cs)
    G = Matrix{Any}(undef, length(qs), length(cs))
    Threads.@threads :dynamic for n in eachindex(G)
        i, j = Tuple(CartesianIndices(G)[n])
        G[n] = pulse_pair(k, dev, idle, qs[i], cs[j])
    end
    return G
end

"""Along each coupler amplitude, where the conditional phase is pi: (q, c index, kept)."""
function pi_line(qs, G)
    out = Tuple{Float64,Int,Float64}[]
    for j in axes(G, 2), i in 1:length(qs)-1
        a, b = mod(G[i, j].phase, 2pi) - pi, mod(G[i+1, j].phase, 2pi) - pi
        (a * b <= 0 && abs(a - b) < pi && a != b) || continue
        x = a / (a - b)
        push!(out, (qs[i] + x * (qs[i+1] - qs[i]), j, G[i, j].kept + x * (G[i+1, j].kept - G[i, j].kept)))
    end
    return out
end

"""The point with phase pi that keeps the most of |11>; the map moves after it when it lies on the edge."""
function best_pulses(k, dev, idle, q, c)
    n = k.map["points"]
    for go in 0:3
        qs, cs = range(q - k.map["moving"], q + k.map["moving"]; length = n), range(c - k.map["coupler"], c + k.map["coupler"]; length = n)
        G = map_pulses(k, dev, idle, qs, cs)
        line = pi_line(qs, G)
        isempty(line) && throw(ArgumentError("the conditional phase is not pi anywhere on the map around " *
            "($(round(q; digits = 4)), $(round(c; digits = 4))) V; widen [map]"))
        b = line[argmax(last.(line))]
        edge = b[2] in (1, n) || !(qs[2] < b[1] < qs[n-1])
        (edge && go < 3) || return (; q = b[1], c = cs[b[2]], qs, cs, G, line, edge)
        q, c = b[1], cs[b[2]]
    end
end

# ---------------------------------------------------------------------------
# The case
# ---------------------------------------------------------------------------

"""A line of `[lines]`: `{ delay = 3.0, tails = [[-0.04, 54.0]] }`, ns and shares of a step."""
function read_line(x, where)
    x isa AbstractDict || throw(ArgumentError("$where must be a table { delay, tails }"))
    check_keys(x, where; optional = ("delay", "tails"))
    tails = map(get(x, "tails", [])) do t
        (t isa AbstractVector && length(t) == 2 && all(v -> v isa Real, t) && t[2] > 0 && abs(t[1]) < 1) || throw(ArgumentError(
            "$where: a tail is [share of the step, time constant in ns], got $t"))
        (Float64(t[1]), Float64(t[2]))
    end
    return Line(Float64(get(x, "delay", 0.0)), tails)
end

"""A list of times or ratios that must not be negative."""
function not_negative(x, where)
    v = axis(x, where)
    all(>=(0), v) || throw(ArgumentError("$where must not be negative"))
    return v
end

function read_case(dir)
    c = open_case(dir; sections = ("gate", "search", "map", "spread", "lines", "counter", "after", "scan", "circuits"))
    g = section(c, "gate"; required = ("moving", "other", "coupler", "length", "edge"),
                optional = ("moving_line", "coupler_line", "two_in", "coupler_edge"))
    moving, other, coupler = (task_element(c, g[k], "[gate] $k") for k in ("moving", "other", "coupler"))
    allunique((moving, other, coupler)) || throw(ArgumentError("[gate] moving, other and coupler must differ"))
    two = Symbol(get(g, "two_in", g["moving"]))
    two in (moving, other) || throw(ArgumentError("[gate] two_in must be $moving or $other"))
    0 <= 2 * g["edge"] <= g["length"] || throw(ArgumentError("[gate] two edges of $(g["edge"]) ns do not fit in $(g["length"]) ns"))
    cedge = Float64(get(g, "coupler_edge", g["edge"]))
    0 <= 2cedge <= g["length"] || throw(ArgumentError("[gate] two coupler edges of $cedge ns do not fit in $(g["length"]) ns"))
    l = section(c, "lines"; optional = ("moving", "coupler", "settle", "delays"))
    mline, cline_ = read_line(get(l, "moving", Dict()), "[lines] moving"), read_line(get(l, "coupler", Dict()), "[lines] coupler")
    settle = Float64(get(l, "settle", mline.delay == cline_.delay && isempty(mline.tails) && isempty(cline_.tails) ? 0.0 : 12.0))
    settle >= 0 || throw(ArgumentError("[lines] settle must not be negative"))
    delays = haskey(l, "delays") ? axis(l["delays"], "[lines] delays") : Float64[]
    counter = nothing
    if haskey(c.task, "counter")
        x = section(c, "counter"; required = ("ratio", "length"), optional = ("edge",))
        x["length"] > 0 || throw(ArgumentError("[counter] length must be positive"))
        counter = (ratio = Float64(x["ratio"]), length = Float64(x["length"]), edge = Float64(get(x, "edge", 0.0)))
        0 <= 2 * counter.edge <= counter.length || throw(ArgumentError("[counter] two edges do not fit in its length"))
    end
    x = section(c, "after"; optional = ("gaps", "first", "before"))
    after = haskey(c.task, "after") || haskey(c.task, "scan") ? (gaps = not_negative(get(x, "gaps", [0, 16, 32, 64, 128]), "[after] gaps"),
        first = String.(get(x, "first", ["cz", "qubit", "coupler"])), before = Int(get(x, "before", 20))) : nothing
    if after !== nothing
        all(in(("cz", "qubit", "coupler")), after.first) || throw(ArgumentError("[after] first takes \"cz\", \"qubit\" and \"coupler\""))
        after.before >= 1 || throw(ArgumentError("[after] before must be at least 1"))
    end
    scan = nothing
    if haskey(c.task, "scan")
        x = section(c, "scan"; required = ("ratios", "lengths"), optional = ("edge",))
        scan = (ratios = not_negative(x["ratios"], "[scan] ratios"), lengths = not_negative(x["lengths"], "[scan] lengths"),
                edge = Float64(get(x, "edge", 0.0)))
    end
    s = section(c, "search"; required = ("coupler", "moving"))
    window = axis(s["moving"], "[search] moving")
    length(window) == 2 || throw(ArgumentError("[search] moving takes the two ends of a range, from the idle outwards"))
    m = merge(Dict("moving" => 0.006, "coupler" => 0.03, "points" => 25), section(c, "map"; optional = ("moving", "coupler", "points")))
    m["points"] >= 5 || throw(ArgumentError("[map] points must be at least 5"))
    sp = merge(Dict("draws" => 48, "seed" => 1), section(c, "spread"; optional = ("draws", "seed")))
    qline = line_of(c.device, moving, get(g, "moving_line", nothing))
    circuits = read_circuits(c, moving, other, qline)
    return (; c, spec = c.spec, op = c.op, moving, other, coupler, two, qline, circuits,
            cline = line_of(c.device, coupler, get(g, "coupler_line", nothing)), length = Float64(g["length"]),
            edge = Float64(g["edge"]), cedge, mline, cline_, settle, delays, counter, after, scan, window, search = axis(s["coupler"], "[search] coupler"), map = m, spread = sp)
end

"""Every other transmon of the chip, and how far its 0-1 and 1-2 lines are from the moving member's f01 at the gate."""
function passed(k, dev, q)
    out = []
    here(e, dq) = local_model(dev, e, resolve(dev, OpPoint(merge(k.op.settings,
        Dict{Symbol,Any}(k.qline => get(k.op.settings, k.qline, 0.0) + dq)))), Charge(15, 3)).E
    E = here(k.moving, q)
    for e in element_names(dev)
        (e == k.moving || !occursin("transmon", element(dev, e).type)) && continue
        F = try here(e, q) catch err; err isa Union{LOST,ArgumentError} || rethrow(); continue end
        push!(out, (e, F[2] - E[2], F[3] - F[2] - E[2]))
    end
    return E[2], out
end

says(l::Line) = "$(l.delay) ns late" * join([", tail $A over $tau ns" for (A, tau) in l.tails])

"""
What `[lines] delays`, `[after]` and `[scan]` ask about the gate `q`, `c`, whose numbers are `g`: printed, and
returned as entries of the result file.
"""
function line_effects(k, dev, idle, q, c, g)
    data = Dict{String,Any}()
    mrad(x) = round(Int, 1e3x)
    if !isempty(k.delays)
        found = map(k.delays) do d
            best_pulses(merge(k, (; cline_ = Line(k.cline_.delay + d, k.cline_.tails))), dev, idle, q, c)
        end
        kept = [b.line[argmax(last.(b.line))][3] for b in found]
        data["delay"], data["delay_kept"] = (k.delays, "ns"), (kept, "")
        data["delay_gate"] = ([x[i] for i in 1:2, x in ((b.q, b.c) for b in found)], "V")
        data["delay_on_edge"] = ([b.edge ? 1 : 0 for b in found], "")
        println("  the coupler pulse late by ... ns, both amplitudes tuned again: |11> kept")
        for (d, x) in zip(k.delays, kept)
            println("    ", lpad(round(d; digits = 2), 7), "  ", round(x; digits = 4))
        end
    end
    if k.after !== nothing
        kinds = [[(x, 1) for x in k.after.first]; k.after.before > 1 ? [("cz", k.after.before)] : []]
        R = Matrix{Any}(undef, length(kinds), length(k.after.gaps))
        Threads.@threads :dynamic for n in eachindex(R)
            i, j = Tuple(CartesianIndices(R)[n])
            R[n] = after(k, dev, idle, q, c, k.after.gaps[j]; kind = kinds[i][1], before = kinds[i][2])
        end
        data["after_gap"], data["after_first"] = (k.after.gaps, "ns"), (["$(n == 1 ? "" : "$n ")$x" for (x, n) in kinds], "")
        for (name, unit) in ((:own_moving, "rad"), (:own_other, "rad"), (:phase, "rad"), (:loss, ""), (:flux, ""))
            data["after_$name"] = ([getproperty(x, name) for x in R], unit)
        end
        println("  after another pulse, $(k.moving)'s own phase changes by (mrad), at gaps of ", join(k.after.gaps, ", "), " ns:")
        for i in axes(R, 1)
            println("    ", rpad(data["after_first"][1][i], 9), join([lpad(mrad(x.own_moving), 7) for x in R[i, :]]))
        end
    end
    if k.scan !== nothing
        s = counters(k, dev, idle, q, c)
        data["scan_length"], data["scan_ratio"] = (k.scan.lengths, "ns"), (k.scan.ratios, "")
        data["scan_own"], data["scan_left"], data["scan_phase"], data["scan_kept"] = (s.own, "rad"), (s.left, "rad"), (s.phase, "rad"), (s.kept, "")
        println("  counter pulse behind the gate: what one virtual Z cannot take back of those changes, after 0, 1 or $(k.after.before) gates (mrad)")
        none = findfirst(==(0), k.scan.ratios)
        none === nothing || println("    without: ", mrad(s.left[1, none]))
        for (i, L) in enumerate(k.scan.lengths)
            j = argmin(s.left[i, :])
            println("    ", lpad(L, 6), " ns: least ", lpad(mrad(s.left[i, j]), 5), " at ratio ", round(k.scan.ratios[j]; digits = 3),
                    " (|11> kept ", round(s.kept[i, j]; digits = 4), ", conditional phase moved by ", mrad(turn(s.phase[i, j] - g.phase)), ")")
        end
    end
    return data
end

median_(v) = sort(v)[(length(v) + 1) ÷ 2]
spread_(v) = 1.4826 * median_(abs.(v .- median_(v)))         # of the middle of the draws: a few run away

function run_case(dir)
    k = read_case(dir)
    dev, moved = k.c.device, k.c.moved
    for m in moved
        println("  anchor: ", m.element, " f01 was off by ", round(1e3 * m.missed; digits = 3), " MHz: ", m.parameter, " ",
                round(m.from; sigdigits = 6), " -> ", round(m.to; sigdigits = 6),
                m.sigma > 0 ? " ($(round((m.to - m.from) / m.sigma; digits = 1)) sigma)" : "")
    end
    square = full_swing(k, dev, k.search, k.length)
    square isa String && error("no full swing of $(k.length) ns: $square")
    idle = pulsed(k, dev, 0.0, 0.0)
    v11 = idle.V[:, dressed_index(idle, both(k))[1]]
    say(q, c) = "$(k.moving) $(round(q; digits = 4)) V, $(k.coupler) $(round(c; digits = 4)) V"
    println("cz_gate: square pulse of $(k.length) ns: ", say(square[1], square[2]))

    # the swings the version's own uncertainty allows, each anchored to the same f01
    n = Int(k.spread["draws"])
    draws = Vector{Any}(nothing, n)
    devices = k.c.version == "design" || n == 0 ? Device[] : sample_devices(k.c.twin, k.c.version, n; seed = Int(k.spread["seed"]))
    Threads.@threads :dynamic for i in eachindex(devices)
        draws[i] = try
            full_swing(k, first(anchored(k.c, devices[i])), k.search, k.length)
        catch err
            err isa Union{LOST,ArgumentError} || rethrow()  # a draw whose element cannot reach its measured f01
        end
    end
    ok = filter(x -> x isa Tuple, draws)
    if !isempty(ok)
        println("  ", length(ok), " of ", n, " draws: ", k.moving, " ± ", round(1e3 * spread_(first.(ok)); digits = 1), " mV, ",
                k.coupler, " ± ", round(1e3 * spread_(getindex.(ok, 2)); digits = 1), " mV")
        2 * length(ok) < n && println("  WARNING: most draws have no full swing; the version does not support this prediction")
    end

    # with edges the coupling is on for length - edge: that is where the map starts
    start = k.cedge > 0 ? full_swing(k, dev, k.search, k.length - k.cedge) : square
    start isa String && (start = square)
    b = best_pulses(k, dev, idle, start[1] / delivered(k, k.mline), start[2] / delivered(k, k.cline_))
    g = pulse_pair(k, dev, idle, b.q, b.c; dt = 0.1)
    println("  with edges of $(k.edge) ns: ", say(b.q, b.c), "; |11> kept ", round(g.kept; digits = 4), ", single excitations ",
            round(g.kept_moving; digits = 4), " ($(k.moving)) and ", round(g.kept_other; digits = 4), " ($(k.other))")
    b.edge && println("  WARNING: that point is on the edge of the map; widen [map]")

    more = line_effects(k, dev, idle, b.q, b.c, g)
    k.circuits === nothing || merge!(more, circuit_effects(k, dev, idle, b.q, b.c))

    f_there, near = passed(k, dev, b.q)
    cs = range(square[2] - k.map["coupler"], square[2] + k.map["coupler"]; length = k.map["points"])
    qs = range(square[1] - k.map["moving"], square[1] + k.map["moving"]; length = k.map["points"])
    P = [returned(k, dev, v11, q, c, k.length) for q in qs, c in cs]
    grid(f) = [getproperty(x, f) for x in b.G]
    data = Dict{String,Any}(
        "square" => ([square[1], square[2]], "V"), "square_coupler_off" => (square[3], "V"),
        "square_moving" => (collect(qs), "V"), "square_coupler" => (collect(cs), "V"), "square_returned" => (P, ""),
        "gate" => ([b.q, b.c], "V"), "gate_phase" => (g.phase, "rad"), "gate_kept" => (g.kept, ""),
        "gate_own_moving" => (g.own_moving, "rad"), "gate_own_other" => (g.own_other, "rad"),
        "gate_kept_moving" => (g.kept_moving, ""), "gate_kept_other" => (g.kept_other, ""), "gate_on_edge" => (b.edge ? 1 : 0, ""),
        "map_moving" => (collect(b.qs), "V"), "map_coupler" => (collect(b.cs), "V"),
        "map_phase" => (grid(:phase), "rad"), "map_kept" => (grid(:kept), ""),
        "line_moving" => ([x[1] for x in b.line], "V"), "line_coupler" => ([b.cs[x[2]] for x in b.line], "V"),
        "line_kept" => ([x[3] for x in b.line], ""), "moving_f01" => (f_there, "GHz"))
    merge!(data, more)
    if !isempty(ok)
        data["draws"] = ([x[i] for i in 1:2, x in ok], "V")
        data["draws_tried"] = (n, "")
    end
    if !isempty(near)
        data["near"] = (string.(first.(near)), "")
        data["near_f01"], data["near_f12"] = (getindex.(near, 2), "GHz"), (getindex.(near, 3), "GHz")
    end
    if !isempty(moved)
        data["anchor"] = (["$(m.element).$(m.parameter)" for m in moved], "")
        data["anchor_f01"] = ([k.c.f01[m.element] for m in moved], "GHz")
        data["anchor_missed"] = ([m.missed for m in moved], "GHz")
    end
    attrs = Dict{String,Any}("moving" => string(k.moving), "other" => string(k.other), "coupler" => string(k.coupler),
                             "moving_line" => string(k.qline), "coupler_line" => string(k.cline),
                             "length_ns" => k.length, "edge_ns" => k.edge, "coupler_edge_ns" => k.cedge,
                             "lines" => "moving $(says(k.mline)); coupler $(says(k.cline_)); settle $(k.settle) ns",
                             "counter" => k.counter === nothing ? "none" : "ratio $(k.counter.ratio), $(k.counter.length) ns, edges $(k.counter.edge) ns")
    out = write_result(results_path(k.c), case_provenance(k.c), data; attrs)
    println("  -> ", out)
    return out
end

end # module CZGate
