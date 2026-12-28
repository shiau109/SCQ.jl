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

"""
    pulse_pair(k, dev, idle, q, c; dt) -> (; phase, kept, own_moving, own_other, kept_moving, kept_other)

Both pulses together, `k.length` ns with edges of `k.edge` ns. `phase`: the conditional phase; `kept`:
|11> that is |11> again; `own_*`: each member's own phase against its idle frame, which a virtual Z
takes back; `kept_*`: a single excitation that stayed. The levels of one element are not mixed by its
moving flux, as in `SCQ.Dynamics`.
"""
function pulse_pair(k, dev, idle, q, c; dt = 0.5)
    names = (Dict{Symbol,Int}(), Dict(k.other => 1), Dict(k.moving => 1), both(k))
    col = [dressed_index(idle, l)[1] for l in names]
    n = ceil(Int, k.length / dt)
    h = k.length / n
    psi, seen = idle.V[:, col], Dict{Float64,Matrix{ComplexF64}}()
    for i in 1:n
        s = height((i - 0.5) * h, k.length, k.edge)
        U = get!(seen, round(s; digits = 9)) do
            sp = pulsed(k, dev, q * s, c * s)
            sp.V * Diagonal(cis.(-2pi .* sp.E .* h)) * sp.V'
        end
        psi = U * psi
    end
    a = [dot(idle.V[:, col[j]], psi[:, j]) for j in 1:4]
    phi = angle.(a) .+ 2pi .* idle.E[col] .* k.length
    turn(x) = mod(x + pi, 2pi) - pi
    return (phase = turn(phi[4] - phi[3] - phi[2] + phi[1]), kept = abs2(a[4]), own_moving = turn(phi[3] - phi[1]),
            own_other = turn(phi[2] - phi[1]), kept_moving = abs2(a[3]), kept_other = abs2(a[2]))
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

function read_case(dir)
    c = open_case(dir; sections = ("anchor", "gate", "search", "map", "spread"))
    g = section(c, "gate"; required = ("moving", "other", "coupler", "length", "edge"),
                optional = ("moving_line", "coupler_line", "two_in"))
    moving, other, coupler = Symbol(g["moving"]), Symbol(g["other"]), Symbol(g["coupler"])
    allunique((moving, other, coupler)) || throw(ArgumentError("[gate] moving, other and coupler must differ"))
    for e in (moving, other, coupler)
        haskey(c.spec.reps, e) || throw(ArgumentError("[gate] $e is not in [model]"))
    end
    two = Symbol(get(g, "two_in", g["moving"]))
    two in (moving, other) || throw(ArgumentError("[gate] two_in must be $moving or $other"))
    0 <= 2 * g["edge"] <= g["length"] || throw(ArgumentError("[gate] two edges of $(g["edge"]) ns do not fit in $(g["length"]) ns"))
    f01, by = Dict{Symbol,Float64}(), Dict{Symbol,Symbol}()
    for (e, v) in section(c, "anchor"; optional = string.(element_names(c.device)))
        if v isa AbstractDict
            check_keys(v, "[anchor] $e"; required = ("f01",), optional = ("by",))
            by[Symbol(e)] = Symbol(get(v, "by", "Ej"))
        end
        f01[Symbol(e)] = v isa AbstractDict ? v["f01"] : v
    end
    s = section(c, "search"; required = ("coupler", "moving"))
    window = axis(s["moving"], "[search] moving")
    length(window) == 2 || throw(ArgumentError("[search] moving takes the two ends of a range, from the idle outwards"))
    m = merge(Dict("moving" => 0.006, "coupler" => 0.03, "points" => 25), section(c, "map"; optional = ("moving", "coupler", "points")))
    m["points"] >= 5 || throw(ArgumentError("[map] points must be at least 5"))
    sp = merge(Dict("draws" => 48, "seed" => 1), section(c, "spread"; optional = ("draws", "seed")))
    return (; c, spec = c.spec, op = c.op, moving, other, coupler, two, qline = line_of(c.device, moving, get(g, "moving_line", nothing)),
            cline = line_of(c.device, coupler, get(g, "coupler_line", nothing)), length = Float64(g["length"]),
            edge = Float64(g["edge"]), window, search = axis(s["coupler"], "[search] coupler"), map = m, spread = sp, f01, by)
end

"""The device of the gate: anchored to the measured f01 when the task has them."""
anchored(k, dev) = isempty(k.f01) ? (dev, []) : anchor(dev, k.op, k.spec, k.f01; k.by)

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

median_(v) = sort(v)[(length(v) + 1) ÷ 2]
spread_(v) = 1.4826 * median_(abs.(v .- median_(v)))         # of the middle of the draws: a few run away

function run_case(dir)
    k = read_case(dir)
    dev, moved = anchored(k, k.c.device)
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
            full_swing(k, first(anchored(k, devices[i])), k.search, k.length)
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
    start = k.edge > 0 ? full_swing(k, dev, k.search, k.length - k.edge) : square
    start isa String && (start = square)
    b = best_pulses(k, dev, idle, start[1], start[2])
    g = pulse_pair(k, dev, idle, b.q, b.c; dt = 0.1)
    println("  with edges of $(k.edge) ns: ", say(b.q, b.c), "; |11> kept ", round(g.kept; digits = 4), ", single excitations ",
            round(g.kept_moving; digits = 4), " ($(k.moving)) and ", round(g.kept_other; digits = 4), " ($(k.other))")
    b.edge && println("  WARNING: that point is on the edge of the map; widen [map]")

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
        data["anchor_f01"] = ([k.f01[m.element] for m in moved], "GHz")
        data["anchor_missed"] = ([m.missed for m in moved], "GHz")
    end
    attrs = Dict{String,Any}("moving" => string(k.moving), "other" => string(k.other), "coupler" => string(k.coupler),
                             "moving_line" => string(k.qline), "coupler_line" => string(k.cline),
                             "length_ns" => k.length, "edge_ns" => k.edge)
    out = write_result(results_path(k.c), case_provenance(k.c), data; attrs)
    println("  -> ", out)
    return out
end

end # module CZGate
