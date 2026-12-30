# The gate in random circuits: what a benchmark of two-qubit Cliffords should read, which cause makes how much of
# it, and which virtual Zs the circuits want. Included by workflow.jl.

const MEMBERS = (:moving, :other)                          # the order of a state |moving other>
const HELD = ((false, false), (false, true), (true, false), (true, true))     # is the member excited in state 1 to 4

"""
What the circuits need of a gate, phases in rad and times in ns:

- `slot`: its length, counter pulse included; `kept`: |11> that is |11> again after one gate;
- `gap`, `change[s, i]`: how the phase of state s = |01>, |10>, |11> after a gate changes when another one ended
  `gap[i]` before it. Several earlier gates add up, since a line is linear;
- `left_q[i]`, `left_c[i]`: the volts that one gate leaves on the two lines `gap[i]` after its end; `shift(q, c)`: the
  GHz by which they move the three states of an idle pair; `settle`: ns behind a gate that belong to the gate itself;
- `slope`: rad of the moving member's own phase per volt that its line stands off during the gate; `zz` (GHz) at idle.
"""
const GATE_IN_CIRCUITS = (:slot, :kept, :gap, :change, :left_q, :left_c, :shift, :settle, :slope, :zz)

"""Gaps close enough together for `change` and what is left on the lines to be read between them."""
function gaps_for(k)
    slowest = maximum(t -> t[2], [k.mline.tails; k.cline_.tails]; init = 0.0)
    slowest == 0 && return [0.0]
    out = [0.0]
    while out[end] < 5slowest
        push!(out, out[end] + max(4.0, out[end] / 3))
    end
    return out
end

"""Angles, each brought next to the one behind it: at long gaps nothing is left, so the last is near 0."""
function unwrapped(x)
    y = turn.(x)
    for i in length(y)-1:-1:1
        y[i] = y[i+1] + turn(y[i] - y[i+1])
    end
    return y
end

"""What the circuits need of the gate `q`, `c`, counter pulse of `k` included."""
function in_circuits(k, dev, idle, q, c; dt = 0.5)
    alone, gaps = one_gate(k, dev, idle, q, c; dt), gaps_for(k)
    late, ended = Vector{Any}(undef, length(gaps)), closes(k) - whole(k) + 12
    Threads.@threads :dynamic for i in eachindex(gaps)              # long after a gate only its flux is there, no state of it
        late[i] = gaps[i] > ended ? after(k, dev, idle, q, c, gaps[i]; dt, alone, watch = 0.0) : after(k, dev, idle, q, c, gaps[i]; dt, alone)
    end
    own_other, own_moving, phase = (unwrapped([getproperty(x, f) for x in late]) for f in (:own_other, :own_moving, :phase))
    ends = whole(k) .+ gaps
    left_q, left_c = arrives(k.mline, gate_pulses(k, q), ends), arrives(k.cline_, coupler_pulses(k, c), ends)
    at(dq, dc) = (sp = pulsed(k, dev, dq, dc); E = sp.E[four(k, sp)]; E[2:4] .- E[1])
    E0, settle = at(0.0, 0.0), closes(k) - whole(k)
    seen = [abs.(v[gaps.>=settle]) for v in (left_q, left_c)]
    hq, hc = (max(maximum(v; init = 0.0), 1e-5) for v in seen)
    up, down, coup = at(hq, 0.0) .- E0, at(-hq, 0.0) .- E0, (at(0.0, hc) .- at(0.0, -hc)) ./ 2hc
    a, b = (up .- down) ./ 2hq, (up .+ down) ./ 2hq^2
    h = 2e-3 * abs(q)
    off(s) = one_gate(k, dev, idle, q, c; dt, stands = s).angle
    d = off(h) .- off(-h)
    return (; slot = whole(k), kept = alone.kept[4], gap = gaps, change = permutedims([own_other own_moving own_other .+ own_moving .+ phase]),
            left_q, left_c, shift = (x, y) -> a .* x .+ b .* x^2 .+ coup .* y, settle, slope = turn(d[3] - d[1]) / 2h,
            zz = E0[3] - E0[2] - E0[1])
end

"""`y` at `x` between the points of `xs`; 0 beyond the last one."""
function between(xs, y, x)
    x > xs[end] && return zero(eltype(y))
    i = clamp(searchsortedlast(xs, x), 1, max(length(xs) - 1, 1))
    length(xs) == 1 && return y[1]
    return y[i] + (x - xs[i]) / (xs[i+1] - xs[i]) * (y[i+1] - y[i])
end

"""
    clocked(g, layers, pulse) -> (; phase, time, gates)

The phases (rad) that the lines give |01>, |10>, |11> in every layer of a circuit, how long each layer lasts (ns), and how
many gates it has. During a gate: the change that all earlier gates make, and what they left on the lines; else only that.
"""
function clocked(g, layers, pulse)
    phase, time, ends, t = zeros(3, length(layers)), zeros(length(layers)), Float64[], 0.0
    reach = g.gap[end]
    memory = any(!=(0), g.change) || any(!=(0), g.left_q) || any(!=(0), g.left_c)
    for (n, l) in enumerate(layers)
        time[n] = l == CZ ? g.slot : pulse
        if memory
            filter!(e -> t - e <= reach, ends)
            if l == CZ
                for e in ends, s in 1:3
                    phase[s, n] += between(g.gap, view(g.change, s, :), t - e)
                end
            end
            steps = max(ceil(Int, time[n] / 4), 1)
            h = time[n] / steps
            for i in 1:steps
                now = t + (i - 0.5) * h
                old = filter(e -> now - e >= g.settle, ends)
                isempty(old) && continue
                left = (sum(e -> between(g.gap, y, now - e), old) for y in (g.left_q, g.left_c))
                phase[:, n] .-= 2pi * h .* g.shift(left...)
            end
        end
        t += time[n]
        l == CZ && push!(ends, t)
    end
    return (; phase, time, gates = count(==(CZ), layers))
end

"""
What the pair suffers besides its lines: `t1`, `t2` (echo) and `slow` = the rate (1/ns) of the slow part of T2*, each a
pair (moving, other), `Inf` or 0 when left out; `t1_gate`: T1 of the moving member while it is pulsed; `flux`: slow flux noise as
volts on the moving line; `excess`: the error of one pulse of each member beyond its T1 and T2; `loss`, `lines`, `zz`: whether these count.
"""
const NOTHING_ELSE = (t1 = (Inf, Inf), t2 = (Inf, Inf), t1_gate = Inf, slow = (0.0, 0.0), flux = 0.0, excess = (0.0, 0.0), loss = false, lines = false, zz = false)

"""
`[circuits]`: the times of the pair and of its pulses (ns), what was measured of its noise, and which circuits to play.
"""
function read_circuits(c, moving, other, line)
    haskey(c.task, "circuits") || return nothing
    x = section(c, "circuits"; required = ("pulse", "t1", "t2"),
                optional = ("t2star", "t1_gate", "flux_noise", "pulse_error", "depths", "sequences", "draws", "seed", "measured"))
    where_ = "[circuits]"
    function of_both(key)
        v = x[key]
        v isa AbstractDict || throw(ArgumentError("$where_ $key must be a table { $moving = ..., $other = ... }"))
        check_keys(v, "$where_ $key"; required = (string(moving), string(other)))
        return positive(v[string(moving)], "$key $moving"), positive(v[string(other)], "$key $other")
    end
    positive(v, key) = v isa Real && !(v isa Bool) && v > 0 ? Float64(v) : throw(ArgumentError("$where_ $key must be a positive number"))
    pulse, t1, t2 = positive(x["pulse"], "pulse"), of_both("t1"), of_both("t2")
    all(t2 .<= 2 .* t1) || throw(ArgumentError("$where_ t2 must not be longer than 2 t1"))
    slow = (0.0, 0.0)
    if haskey(x, "t2star")
        s = of_both("t2star")
        all(s .<= t2) || throw(ArgumentError("$where_ t2star must not be longer than t2: t2 is the echo's"))
        slow = sqrt.(1 .- s ./ t2) ./ s                   # exp(-t / t2 - (slow t)^2) is 1/e at t2star
    end
    excess, below = (0.0, 0.0), Symbol[]
    if haskey(x, "pulse_error")
        r = of_both("pulse_error")
        all(<(0.5), r) || throw(ArgumentError("$where_ pulse_error is the error of one pulse, a share below 0.5"))
        excess = max.(r .- limit.(pulse, t1, t2), 0.0)
        below = [e for (e, d) in zip((moving, other), excess) if d == 0]
    end
    flux = 0.0
    if haskey(x, "flux_noise")
        M = Dict(flux_lines_reaching(c.device, moving))[line]
        flux = positive(x["flux_noise"], "flux_noise") / abs(nominal(M))
    end
    depths = haskey(x, "depths") ? x["depths"] : [1, 2, 4, 6, 8, 12, 16, 24, 32]
    depths isa AbstractVector && all(d -> d isa Integer && d >= 1, depths) && length(depths) >= 3 && allunique(depths) && issorted(depths) ||
        throw(ArgumentError("$where_ depths must be at least three whole numbers of Cliffords, rising"))
    whole_(key, default) = (v = get(x, key, default); v isa Integer && v >= 1 ? Int(v) : throw(ArgumentError("$where_ $key must be a whole number, 1 or more")))
    m = get(x, "measured", nothing)
    m = m === nothing ? nothing : m isa Real ? (Float64(m), 0.0) :
        m isa AbstractVector && length(m) == 2 && all(v -> v isa Real, m) ? (Float64(m[1]), Float64(m[2])) :
        throw(ArgumentError("$where_ measured is the error per Clifford, or [error, its uncertainty], as shares"))
    m === nothing || 0 < m[1] < 0.75 || throw(ArgumentError("$where_ measured is a share: 0.03 for 3 %"))
    suffers = merge(NOTHING_ELSE, (; t1, t2, t1_gate = haskey(x, "t1_gate") ? positive(x["t1_gate"], "t1_gate") : Inf, slow, flux, excess,
                                   loss = true, lines = true, zz = true))
    return (; pulse, suffers, below, given = haskey(x, "pulse_error"), depths = Int.(depths), sequences = whole_("sequences", 40),
            draws = whole_("draws", 4), seed = whole_("seed", 1), measured = m)
end

"""Average error of a pulse of `t` ns from T1 and T2 alone."""
limit(t, t1, t2) = (3 - exp(-t / t1) - 2exp(-t / t2)) / 6

"""One member's decay over `t` ns, on a density matrix written as a vector: the member is the left factor when `left`."""
function decay(t, t1, t2, left)
    p, f = -expm1(-t / t1), exp(-t / t2)
    M = zeros(16, 16)
    bit(s) = left ? (s - 1) >> 1 : (s - 1) & 1
    flip(s) = left ? xor(s - 1, 2) + 1 : xor(s - 1, 1) + 1
    for i in 1:4, j in 1:4
        n = i + 4 * (j - 1)
        M[n, n] = bit(i) != bit(j) ? f : bit(i) == 1 ? 1 - p : 1.0
        bit(i) == bit(j) == 1 && (M[flip(i)+4*(flip(j)-1), n] = p)
    end
    return M
end

"""A pulse error of average size `r` on one member, in no direction: with probability 2r its state is lost to a mixed one."""
function blur(r, left)
    P = (ComplexF64[0 1; 1 0], ComplexF64[0 -1im; 1im 0], ComplexF64[1 0; 0 -1])
    big(p) = left ? kron(p, NONE) : kron(NONE, p)
    return real.((1 - 1.5r) * Matrix(I, 16, 16) + r / 2 * sum(kron(conj(big(p)), big(p)) for p in P))
end

"""Every layer as a matrix on the density matrix: the pulses, their excess, and the decay that goes on meanwhile."""
function layer_maps(g, x, pulse)
    maps = Dict{LAYER,Matrix{ComplexF64}}()
    rest = decay(pulse, x.t1[1], x.t2[1], true) * decay(pulse, x.t1[2], x.t2[2], false)
    for a in 0:6, b in 0:6
        (a, b) == (0, 0) && continue
        U = unitary((a, b))
        maps[(a, b)] = rest * (a == 0 ? I : blur(x.excess[1], true)) * (b == 0 ? I : blur(x.excess[2], false)) * kron(conj(U), U)
    end
    # the dephasing of the moving member stays what it is; only its decay changes while it is pulsed
    white = 1 / x.t2[1] - 1 / 2x.t1[1]
    held = x.t1_gate == Inf || x.t1[1] == Inf ? x.t1[1] : x.t1_gate
    maps[CZ] = decay(g.slot, held, 1 / (white + 1 / 2held), true) * decay(g.slot, x.t1[2], x.t2[2], false) * kron(unitary(CZ), unitary(CZ))
    return maps
end

"""
    survival(g, circuits, clocks, x, vz; pulse, draws, seed) -> |00> left (depth x sequence)

`vz`: the virtual Z (rad) added behind every gate, on (moving, other). `draws` settings of the slow noise per sequence.
"""
function survival(g, circuits, clocks, x, vz; pulse, draws, seed)
    maps, dice = layer_maps(g, x, pulse), Dice(UInt64(seed) + 7919)
    slow = x.slow != (0.0, 0.0) || x.flux != 0
    out = zeros(length(circuits[1]), length(circuits))
    noise = [ntuple(_ -> dice(), 3) for _ in 1:(slow ? draws : 1), _ in circuits]
    share = sqrt(x.loss ? g.kept : 1.0)
    Threads.@threads for s in eachindex(circuits)
        rho, next = zeros(ComplexF64, 16), zeros(ComplexF64, 16)
        for d in axes(noise, 1), m in eachindex(circuits[s])
            fill!(rho, 0)
            rho[1] = 1
            # opposite noise in every other draw: what is odd in it cancels
            z = slow ? (isodd(d) ? noise[d, s] : .-noise[d-1, s]) : (0.0, 0.0, 0.0)
            for (n, l) in enumerate(circuits[s][m])
                t = clocks[s][m].time[n]
                p = x.lines ? @view(clocks[s][m].phase[:, n]) : (0.0, 0.0, 0.0)
                mov, oth = sqrt(2) * x.slow[1] * z[1] * t, sqrt(2) * x.slow[2] * z[2] * t
                both_ = x.zz && l != CZ ? -2pi * g.zz * t : 0.0
                if l == CZ
                    mov, oth = mov + vz[1] + g.slope * x.flux * z[3], oth + vz[2]
                end
                a = (0.0, p[1] + oth, p[2] + mov, p[3] + mov + oth + both_)
                half = l == CZ ? 1.0 : 0.5                                 # half before a pulse, half after it
                twist!(rho, a, half)
                if l == CZ && share != 1
                    for i in 1:4
                        rho[4+4*(i-1)] *= share
                        rho[i+12] *= share
                    end
                end
                mul!(next, maps[l], rho)
                rho, next = next, rho
                l == CZ || twist!(rho, a, half)
            end
            out[m, s] += real(rho[1]) / size(noise, 1)
        end
    end
    return out
end

function twist!(rho, a, w)
    f = cis.(w .* a)
    for j in 1:4, i in 1:4
        rho[i+4*(j-1)] *= f[i] * conj(f[j])
    end
end

"""The error per Clifford: 3/4 (1 - p) of the best `A p^m + 1/4` through the mean over the sequences."""
function per_clifford(depths, y)
    A(p) = (v = p .^ depths; dot(v, y .- 0.25) / dot(v, v))
    miss(p) = sum(abs2, A(p) .* p .^ depths .+ 0.25 .- y)
    return 0.75 * (1 - least(miss, 0.3, 1.0))
end

"""Where `f` is least between `a` and `b` (one minimum), to 1e-7."""
function least(f, a, b)
    r = (sqrt(5) - 1) / 2
    c, d = b - r * (b - a), a + r * (b - a)
    fc, fd = f(c), f(d)
    while b - a > 1e-7
        if fc < fd
            b, d, fd = d, c, fc
            c = b - r * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + r * (b - a)
            fd = f(d)
        end
    end
    return (a + b) / 2
end

"""The virtual Zs that leave the most of |00> in the circuits, starting from what the lines do on average."""
function wanted(g, circuits, clocks, x; pulse)
    x.lines || return (0.0, 0.0)
    phases = [clocks[s][m].phase[i, n] for i in (2, 1), s in eachindex(circuits) for m in eachindex(circuits[s]) for n in eachindex(circuits[s][m]) if circuits[s][m][n] == CZ]
    isempty(phases) && return (0.0, 0.0)
    by = reshape(phases, 2, :)
    v = [-sum(by[1, :]) / size(by, 2), -sum(by[2, :]) / size(by, 2)]
    quiet = merge(NOTHING_ELSE, (; lines = true, x.zz))
    lost(a, b) = -sum(survival(g, circuits, clocks, quiet, (a, b); pulse, draws = 1, seed = 1))
    for reach in (0.6, 0.15)
        v[1] = search_near(a -> lost(a, v[2]), v[1], reach)
        v[2] = search_near(b -> lost(v[1], b), v[2], reach)
    end
    return (v[1], v[2])
end

"""The least of `f` within `reach` of `x`: seven points, then a parabola through the best three."""
function search_near(f, x, reach)
    xs = range(x - reach, x + reach; length = 7)
    ys = f.(xs)
    i = clamp(argmin(ys), 2, 6)
    a, b, c = ys[i-1], ys[i], ys[i+1]
    bend = a - 2b + c
    return bend <= 0 ? xs[argmin(ys)] : xs[i] + clamp((a - c) / 2bend, -1, 1) * step(xs)
end

"""
    budget(g, r) -> (; epc, err, causes, alone, without, vz, epc_isolated, clifford, gates)

`r`: the `[circuits]` of the case. `epc`: the error per Clifford with everything in; `err`: how much another choice of
as many sequences would move it; `alone[i]`: with cause i only; `without[i]`: with everything but it, so
`epc - without[i]` is what removing it buys. `epc_isolated`: with the virtual Zs of a gate that nothing precedes.
`parts = false`: only `epc` and `vz`.
"""
function budget(g, r; circuits = random_circuits(r.depths, r.sequences; seed = r.seed), parts = true)
    clocks = [[clocked(g, l, r.pulse) for l in c] for c in circuits]
    settings = (; r.pulse, r.draws, r.seed)
    all_ = r.suffers
    vz = wanted(g, circuits, clocks, all_; r.pulse)
    run(x; v = x.lines ? vz : (0.0, 0.0)) = survival(g, circuits, clocks, x, v; settings...)
    epc(y) = per_clifford(r.depths, vec(sum(y; dims = 2)) ./ size(y, 2))
    full = run(all_)
    parts || return (; epc = epc(full), vz)
    n = size(full, 2)
    leave = [epc(full[:, 1:n.!=i]) for i in 1:n]           # jackknife
    err = n > 1 ? sqrt((n - 1) / n * sum(abs2, leave .- sum(leave) / n)) : NaN
    names = [f for f in (:t1, :t2, :slow, :flux, :lines, :loss, :excess, :zz) if getproperty(all_, f) != getproperty(NOTHING_ELSE, f)]
    only_(f) = f == :t1 ? (; t1 = all_.t1, t1_gate = all_.t1_gate, t2 = 2 .* all_.t1) :
               f == :t2 ? (; t2 = pure.(all_.t1, all_.t2)) : NamedTuple{(f,)}((getproperty(all_, f),))
    gone(f) = f == :t1 ? (; t1 = (Inf, Inf), t1_gate = Inf, t2 = pure.(all_.t1, all_.t2)) :
              f == :t2 ? (; t2 = 2 .* all_.t1) : NamedTuple{(f,)}((getproperty(NOTHING_ELSE, f),))
    alone = [epc(run(merge(NOTHING_ELSE, only_(f)))) for f in names]
    without = [epc(run(merge(all_, gone(f)))) for f in names]
    last_ = [c[end] for c in clocks]
    m = length(circuits) * (maximum(r.depths) + 1)
    return (; epc = epc(full), err, causes = String.(names), alone, without, vz, epc_isolated = epc(run(all_; v = (0.0, 0.0))),
            floor = epc(run(merge(NOTHING_ELSE, (; all_.t1, all_.t2, all_.t1_gate)))),
            clifford = sum(sum(c.time) for c in last_) / m, gates = sum(c.gates for c in last_) / m)
end

"""T2 without the part that comes from T1."""
pure(t1, t2) = 1 / max(1 / t2 - 1 / 2t1, 0.0)

const CAUSE = Dict("t1" => "T1", "t2" => "dephasing seen by an echo", "slow" => "slow noise at idle (T2*)", "flux" => "slow flux noise in the gate",
                   "lines" => "the gates before, through the lines", "loss" => "|11> lost by the gate", "excess" => "pulses beyond T1, T2", "zz" => "ZZ between the gates")

"""A share in percent with two decimals, `n` characters wide."""
function percent(x, n = 0)
    c = round(Int, 1e4 * abs(x))
    return lpad(string(x < 0 && c > 0 ? "-" : "", c ÷ 100, ".", lpad(c % 100, 2, '0')), n)
end

"""The error per Clifford with each counter pulse of `[scan]` behind the gate, its time counted (length x ratio)."""
function counters_in_circuits(k, dev, idle, q, c)
    s, r = k.scan, k.circuits
    circuits = random_circuits(r.depths, r.sequences; seed = r.seed)
    return map(CartesianIndices((length(s.lengths), length(s.ratios)))) do n
        L, x = s.lengths[n[1]], s.ratios[n[2]]
        kk = merge(k, (; counter = x == 0 || L == 0 ? nothing : (ratio = x, length = L, edge = min(s.edge, L / 2))))
        budget(in_circuits(kk, dev, idle, q, c), r; circuits, parts = false).epc
    end
end

"""The budget of the gate `q`, `c`: printed, and returned as entries of the result file."""
function circuit_effects(k, dev, idle, q, c)
    r = k.circuits
    g = in_circuits(k, dev, idle, q, c)
    b = budget(g, r)
    pc(x) = percent(x, 6)
    println("  in random circuits (", round(b.gates; digits = 2), " gates and ", round(Int, b.clifford), " ns a Clifford): error per Clifford ",
            percent(b.epc), " +- ", percent(b.err), " %; T1 and T2 alone ", percent(b.floor), " %")
    println("    cause", " "^35, "alone    saved without it (%)")
    for i in sortperm(b.epc .- b.without; rev = true)
        println("    ", rpad(CAUSE[b.causes[i]], 38), pc(b.alone[i]), "   ", pc(b.epc - b.without[i]))
    end
    r.given || println("    not counted: errors of the single-qubit pulses beyond T1 and T2 ([circuits] pulse_error)")
    isempty(r.below) || println("    ", join(r.below, " and "), ": pulse_error is not above what T1 and T2 give; taken as 0 beyond them")
    println("  the circuits want virtual Zs that differ from those of a gate with nothing before it by ", round(b.vz[1]; digits = 2), " rad (", k.moving, ") and ",
            round(b.vz[2]; digits = 2), " rad (", k.other, "); without that change ", percent(b.epc_isolated), " %")
    if r.measured !== nothing
        more = r.measured[1] - b.epc
        println("  measured ", percent(r.measured[1]), " %: ", percent(abs(more)), more >= 0 ? " % is not explained" : " % less than this")
    end
    data = Dict{String,Any}("circuit_epc" => ([b.epc, b.err], ""), "circuit_floor" => (b.floor, ""), "circuit_cause" => (b.causes, ""),
                            "circuit_alone" => (b.alone, ""), "circuit_without" => (b.without, ""), "circuit_virtual_z" => ([b.vz...], "rad"),
                            "circuit_epc_isolated_z" => (b.epc_isolated, ""), "circuit_clifford" => (b.clifford, "ns"), "circuit_gates" => (b.gates, ""),
                            "circuit_gap" => (g.gap, "ns"), "circuit_change" => (g.change, "rad"))
    r.measured === nothing || (data["circuit_measured"] = ([r.measured...], ""))
    if k.scan !== nothing
        E = counters_in_circuits(k, dev, idle, q, c)
        data["scan_epc"] = (E, "")
        println("  with a counter pulse behind the gate, its time counted: error per Clifford")
        none = findfirst(==(0), k.scan.ratios)
        none === nothing || println("    without: ", percent(E[1, none]), " %")
        for (i, L) in enumerate(k.scan.lengths)
            j = argmin(E[i, :])
            println("    ", lpad(L, 6), " ns: least ", percent(E[i, j]), " % at ratio ", round(k.scan.ratios[j]; digits = 3))
        end
    end
    return data
end
