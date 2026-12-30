# What a flux line makes of a pulse, and what that does to the gate: a line that is late, a line whose
# answer to a step settles slowly, a gate with another one in front of it, and a counter pulse behind the
# gate that takes the rest of the flux away. Included by workflow.jl.

"""
How a line answers: `delay` ns late, and a step of height 1 comes out as `1 + sum(A exp(-t / tau))` over
`tails = [(A, tau), ...]`. That is SCQO's convention: A < 0 is a line that is slow to arrive and leaves
flux of the SAME sign behind a pulse.
"""
struct Line
    delay::Float64
    tails::Vector{Tuple{Float64,Float64}}
end
const IDEAL = Line(0.0, [])

"""A pulse on one line: `amp` volts from `start` for `length` ns, with raised-cosine edges of `edge` ns."""
struct Pulse1
    amp::Float64
    start::Float64
    length::Float64
    edge::Float64
end

asked(p::Pulse1, t) = 0 <= t - p.start < p.length ? p.amp * height(t - p.start, p.length, p.edge) : 0.0

"""
    arrives(line, pulses, times; dt = 0.05) -> volts at `times`

What `pulses` become on the way. Each tail is the response `A * integral of dV/ds exp(-(t - s) / tau)`,
stepped exactly for a voltage that is linear between the points of a grid of `dt` ns.
"""
function arrives(l::Line, pulses, times; dt = 0.05)
    isempty(l.tails) && return [sum(p -> asked(p, t - l.delay), pulses; init = 0.0) for t in times]
    first_ = minimum(p -> p.start, pulses; init = first(times)) + l.delay
    n = max(ceil(Int, (last(times) - first_) / dt), 1) + 2
    y, v, rest = zeros(n), 0.0, zeros(length(l.tails))
    for i in 2:n
        w = sum(p -> asked(p, first_ + (i - 1) * dt - l.delay), pulses; init = 0.0)
        for (j, (A, tau)) in enumerate(l.tails)
            f = exp(-dt / tau)
            rest[j] = rest[j] * f + A * (w - v) * (tau / dt) * (1 - f)
        end
        v = w
        y[i] = w + sum(rest)
    end
    return map(times) do t
        x = (t - first_) / dt + 1
        x <= 1 && return 0.0
        i = min(floor(Int, x), n - 1)
        y[i] + (x - i) * (y[i+1] - y[i])
    end
end

"""The pulses of the moving member's line for one gate at `start`: the gate, and the counter pulse behind it."""
function gate_pulses(k, q; start = 0.0, counter = k.counter)
    out = [Pulse1(q, start, k.length, k.edge)]
    counter === nothing || push!(out, Pulse1(-counter.ratio * q, start + k.length, counter.length, counter.edge))
    return out
end
coupler_pulses(k, c; start = 0.0) = [Pulse1(c, start, k.length, k.cedge)]

"""When the first line starts to answer, and when the last one has: the window of one gate is `opens` to `closes`."""
opens(k) = min(0.0, k.mline.delay, k.cline_.delay)
closes(k) = whole(k) + max(0.0, k.mline.delay, k.cline_.delay) + k.settle

"""The share of a pulse that a line has delivered by the middle of a gate: ask for 1 / share as much."""
delivered(k, l::Line) = arrives(l, [Pulse1(1.0, 0.0, k.length, 0.0)], [l.delay + k.length / 2])[1]

"""Length of one gate, counter pulse included."""
whole(k, counter = k.counter) = k.length + (counter === nothing ? 0.0 : counter.length)

"""
    play(k, dev, idle, qp, cp, t0, t1; dt, stands = 0) -> (; angle, kept)

The four states |00>, |other>, |moving> and |11> (`four`) from `t0` to `t1` under the pulses
`qp` and `cp` as they arrive: the phase each picks up against its idle frame, and how much of it is there again.
`stands`: volts by which the moving member's line is off all the time.
"""
function play(k, dev, idle, qp, cp, t0, t1; dt = 0.5, stands = 0.0)
    n = max(ceil(Int, (t1 - t0) / dt), 1)
    h = (t1 - t0) / n
    mid = [t0 + (i - 0.5) * h for i in 1:n]
    q, c = arrives(k.mline, qp, mid) .+ stands, arrives(k.cline_, cp, mid)
    col = four(k, idle)
    psi = idle.V[:, col]
    seen = Dict{Tuple{Float64,Float64},Matrix{ComplexF64}}()         # flat stretches and equal edges come again
    for i in 1:n
        U = get!(seen, (round(q[i]; digits = 9), round(c[i]; digits = 9))) do
            sp = pulsed(k, dev, q[i], c[i])
            sp.V * Diagonal(cis.(-2pi .* sp.E .* h)) * sp.V'
        end
        psi = U * psi
    end
    a = [dot(idle.V[:, col[j]], psi[:, j]) for j in 1:4]
    return (angle = angle.(a) .+ 2pi .* idle.E[col] .* (t1 - t0), kept = abs2.(a))
end

"""Columns of |0,0>, |other>, |moving> and |both> among the eigenstates at idle."""
four(k, idle) = [dressed_index(idle, l)[1] for l in (Dict{Symbol,Int}(), Dict(k.other => 1), Dict(k.moving => 1), both(k))]

turn(x) = mod(x + pi, 2pi) - pi

"""The numbers of one gate from the phases of the four states."""
gate_numbers(phi, kept) = (phase = turn(phi[4] - phi[3] - phi[2] + phi[1]), kept = kept[4], own_moving = turn(phi[3] - phi[1]),
                           own_other = turn(phi[2] - phi[1]), kept_moving = kept[3], kept_other = kept[2])

"""The four states through one gate and nothing before it."""
one_gate(k, dev, idle, q, c; dt = 0.5, stands = 0.0) = play(k, dev, idle, gate_pulses(k, q), coupler_pulses(k, c), opens(k), closes(k); dt, stands)

"""
    after(k, dev, idle, q, c, gap; kind = "cz", before = 1, dt) -> (; own_moving, own_other, phase, loss, flux)

How the gate changes because something played before it, the last of it ending `gap` ns before the gate. Read as
SCQO's `pair_cz_gap_phase` reads it: the phases with the gate minus without it, after the first pulse minus after
nothing. `kind`: "cz" (the gate itself, counter pulse included), "qubit" or "coupler" (only that pulse of it).

Phases are modulo 2 pi: a change beyond pi comes back with the wrong sign.

`before` of them, `gap` ns apart, stand in front. The states are followed from the start of the last one, in the
flux that the earlier ones left, so a train may be long; `watch` ns before the gate is enough when the last one has long
ended. `flux` is the flux on the moving member's line where the
gate starts, as a share of its pulse.
"""
function after(k, dev, idle, q, c, gap; kind = "cz", before = 1, dt = 0.5, alone = one_gate(k, dev, idle, q, c; dt), watch = whole(k) + gap)
    period = whole(k) + gap
    train(f, x) = reduce(vcat, (f(k, x; start = -i * period) for i in before:-1:1); init = Pulse1[])
    q1, c1 = kind == "coupler" ? Pulse1[] : train(gate_pulses, q), kind == "qubit" ? Pulse1[] : train(coupler_pulses, c)
    q2, c2 = gate_pulses(k, q), coupler_pulses(k, c)
    t0, stop = opens(k) - watch, closes(k)
    with, without = play(k, dev, idle, [q1; q2], [c1; c2], t0, stop; dt), play(k, dev, idle, q1, c1, t0, stop; dt)
    d = with.angle .- without.angle .- alone.angle
    d = d .- d[1]
    return (own_moving = turn(d[3]), own_other = turn(d[2]), phase = turn(d[4] - d[3] - d[2]), loss = alone.kept[4] - with.kept[4],
            flux = arrives(k.mline, q1, [k.mline.delay])[1] / q)
end

"""
    counters(k, dev, idle, q, c; dt) -> (; own, left, phase, kept)

Counter pulses of every length and ratio of `[scan]`, on the gate `q`, `c`. `own[i, j, g, b]`: the moving member's
extra phase after 1 (b = 1) or `before` (b = 2) gates at gap g; `left`: half the range of these and of the gate
alone (0), which is what the best single virtual Z cannot take back; `phase` and `kept`: the conditional phase and
the |11> kept of a single gate that carries this counter pulse.
"""
function counters(k, dev, idle, q, c; dt = 0.5)
    s, trains = k.scan, (1, k.after.before)
    own = zeros(length(s.lengths), length(s.ratios), length(k.after.gaps), 2)
    phase, kept = (zeros(length(s.lengths), length(s.ratios)) for _ in 1:2)
    cases = CartesianIndices(phase)
    Threads.@threads :dynamic for n in eachindex(cases)
        i, j = Tuple(cases[n])
        kk = merge(k, (; counter = s.ratios[j] == 0 || s.lengths[i] == 0 ? nothing :
                         (ratio = s.ratios[j], length = s.lengths[i], edge = min(s.edge, s.lengths[i] / 2))))
        alone = one_gate(kk, dev, idle, q, c; dt)
        phase[i, j], kept[i, j] = gate_numbers(alone.angle, alone.kept)[(:phase, :kept)]
        for (g, gap) in enumerate(k.after.gaps), (b, before) in enumerate(trains)
            own[i, j, g, b] = after(kk, dev, idle, q, c, gap; before, dt, alone).own_moving
        end
    end
    left = [(max(0, maximum(own[i, j, :, :])) - min(0, minimum(own[i, j, :, :]))) / 2 for i in axes(own, 1), j in axes(own, 2)]
    return (; own, left, phase, kept)
end
