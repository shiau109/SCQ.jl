# A chain source -> relay -> sink, stepped: swap source-relay, swap relay-sink, empty the relay into its
# resonator by modulating its flux. One step is computed once, as a map of density matrices, and repeated.
#
# What the reset leaves in the relay is not an input: it follows from the tone, the resonator and the timing.

module TrotterChain

using SCQ, LinearAlgebra, SparseArrays

const PARAMETERS = ("swap.ratio", "reset.freq", "reset.flux_amp", "reset.after")
const PREPARED = ("11", "01", "10", "00")                # source, sink

function read_case(dir)
    c = open_case(dir; sections = ("chain", "swap", "reset", "step", "run", "sweep"))
    ch = section(c, "chain"; required = ("source", "relay", "sink", "resonator", "first", "second"))
    who = NamedTuple(Symbol(k) => task_element(c, ch[k], "[chain] $k") for k in ("source", "relay", "sink", "resonator"))
    allunique(values(who)) || throw(ArgumentError("[chain]: source, relay, sink and resonator must differ"))
    element(c.device, who.relay).type == "tunable_transmon" || throw(ArgumentError("[chain] relay: $(who.relay) has no flux"))
    element(c.device, who.resonator).type == "resonator" || throw(ArgumentError("[chain] resonator: $(who.resonator) is not one"))
    gates = map((("first", who.source), ("second", who.sink))) do (k, e)
        g = Symbol(ch[k])
        haskey(c.device.couplings, g) && Set(c.device.couplings[g].between) == Set((e, who.relay)) ||
            throw(ArgumentError("[chain] $k: $g is not a coupling between $e and $(who.relay)"))
        g
    end
    sw = section(c, "swap"; required = ("theta_first", "theta_second", "width", "gap"))
    rs = merge(Dict("phase" => 0.0, "after" => 0.0), section(c, "reset"; required = ("flux_amp", "freq", "width"), optional = ("phase", "after")))
    st = merge(Dict("extra" => 0.0), section(c, "step"; optional = ("extra",)))
    run = merge(Dict("window" => [20, 40], "slice" => 2.0, "dt" => 0.1, "phase_error" => 0.0),
                section(c, "run"; required = ("steps",), optional = ("window", "slice", "dt", "phase_error")))
    run["steps"] isa Integer && run["steps"] >= 25 || throw(ArgumentError("[run] steps: a whole number, at least 25 (what the sink keeps is read there)"))
    w = run["window"]
    w isa AbstractVector && length(w) == 2 && 0 <= w[1] <= w[2] <= run["steps"] ||
        throw(ArgumentError("[run] window: expected [first, last] within the $(run["steps"]) steps"))
    for (t, k, name) in ((sw, "width", "[swap]"), (rs, "width", "[reset]"), (run, "slice", "[run]"), (run, "dt", "[run]"))
        t[k] > 0 || throw(ArgumentError("$name $k must be positive"))
    end
    sweeps = table_array(c, "sweep"; required = ("parameter", "values"))
    length(sweeps) <= 2 || throw(ArgumentError("at most two [[sweep]]"))
    axes_ = map(enumerate(sweeps)) do (i, s)
        s["parameter"] in PARAMETERS || throw(ArgumentError("[[sweep]] $i: parameter must be one of $(join(PARAMETERS, ", "))"))
        (String(s["parameter"]), axis(s["values"], "[[sweep]] $i values"))
    end
    allunique(first.(axes_)) || throw(ArgumentError("[[sweep]]: the same parameter twice"))
    return (; c, who, gates, sw, rs, st, run, sweeps = axes_)
end

# ---------------------------------------------------------------------------
# One stretch of time as a map of density matrices
# ---------------------------------------------------------------------------

"""
The propagator over [t, t + T] in `n` steps of fourth order (two exponentials at the two Gauss points); `H(t)` in rad/ns.
`gone` is what the collapse operators take from each basis state, sum(c' c), which must be diagonal: the amplitude
without a jump.
"""
function propagator(H, t, T, n; gone = zeros(size(H(t), 1)))
    U, h = Matrix{ComplexF64}(I, size(H(t))...), T / n
    quarter = exp.(-gone .* (h / 4))
    turn(A, X) = (F = eigen(Hermitian(A)); F.vectors * (cis.(-F.values .* h) .* (F.vectors' * X)))
    x, lo, hi = sqrt(3) / 6, (3 - 2sqrt(3)) / 12, (3 + 2sqrt(3)) / 12
    for i in 1:n
        A, B = H(t + (i - 0.5 - x) * h), H(t + (i - 0.5 + x) * h)
        U = quarter .* turn(lo .* A .+ hi .* B, turn(hi .* A .+ lo .* B, quarter .* U))
    end
    return U
end

"""The jumps of the collapse operators over a time `t`, on column-stacked density matrices: exp(t sum(conj(c) x c))."""
function jumps(c_ops, t)
    D = size(first(c_ops), 1)
    L = sum(t .* kron(conj(sparse(c)), sparse(c)) for c in c_ops)
    E = term = sparse(ComplexF64(1) * I, D^2, D^2)
    for i in 1:40                                               # a slice is short against every loss: few terms
        term = term * L ./ i
        E += term
        maximum(abs, term.nzval; init = 0.0) < 1e-16 && break
    end
    return E
end

"""sum(c' c) of the collapse operators, which are lowering or number operators: a diagonal."""
function decay(c_ops)
    n = sum(c' * c for c in c_ops)
    norm(n - Diagonal(n)) < 1e-9 * norm(n) || error("the collapse operators do not leave the basis states alone")
    return real.(diag(n))
end

"""Every density matrix of the batch `R` (columns) under `U`."""
function conjugate!(R, U)
    D = size(U, 1)
    A, B = similar(U), similar(U)
    for x in eachcol(R)
        copyto!(A, x)
        mul!(B, U, A); mul!(A, B, U')
        copyto!(x, A)
    end
    return R
end

"""
    stretch(H, c_ops, T; slice, dt, still) -> matrix on column-stacked density matrices

What is lost is lost at every `dt`, together with the coherent part; where it goes (the jumps) is added between slices of about
`slice` ns. With `still = true` the Hamiltonian does not change and one slice is raised to a power.
"""
function stretch(H, c_ops, T; slice, dt, still)
    D = size(H(0.0), 1)
    R = Matrix{ComplexF64}(I, D^2, D^2)
    T == 0 && return R
    n = max(1, ceil(Int, T / slice))
    half, gone = jumps(c_ops, T / n / 2), decay(c_ops)
    if still
        U = propagator(H, 0.0, T / n, max(1, ceil(Int, T / n / dt)); gone)
        return (half * kron(conj(U), U) * half)^n
    end
    for i in 1:n
        R = half * R
        conjugate!(R, propagator(H, (i - 1) * T / n, T / n, max(1, ceil(Int, T / n / dt)); gone))
        R = half * R
    end
    return R
end

# ---------------------------------------------------------------------------
# The pieces of a step
# ---------------------------------------------------------------------------

_dense(q) = Matrix{ComplexF64}(q.data)

"""The Hamiltonian of a stretch in which only `s` moves something, from t = 0."""
function hamiltonian(k, dev, s, T)
    m = time_model(dev, k.c.op, k.c.spec, s, range(0.0, T; length = max(2, ceil(Int, 20T) + 1)))
    return t -> _dense(m.H(t))
end

"""The Hamiltonian with every switched coupling off."""
off!(k, s) = (foreach(g -> haskey(s.gates, g) || gate!(s, g, -2.0, -1.0), k.gates); s)

index(sys, levels...) = bare_index(sys, Dict{Symbol,Int}(levels...))

"""The flux of the relay at which it is as high as `e`, both seen with everything that stays coupled."""
function meeting_flux(k, dev, e)
    r = k.who.relay
    none = with_params(dev, Dict{Any,Param}((g, :g) => Param(Fixed(0.0), :freq) for g in k.gates))
    goal = predict(none, :f01, e, k.c.op, ModelSpec(e => k.c.spec.reps[e]))
    pair = ModelSpec(r => k.c.spec.reps[r], k.who.resonator => k.c.spec.reps[k.who.resonator])
    f01(phi) = predict(none, :f01, r, at_point(k.c.op, r; flux = phi), pair)
    want, phi = goal, 0.0
    for _ in 1:6                                                # the resonator pushes the relay down by a few MHz
        phi = flux_for(dev, k.c.op, r, want)
        want += goal - f01(phi)
    end
    return abs(phi)
end

"""
The device with the switched couplings as strong as the angles ask, the flux of the relay in each swap, and the angles found.
A coupling that is never off adds to the switched one, which then has to be weaker, stronger or of the other sign.
"""
function set_swaps(k, dev, theta)
    T, r, sys = Float64(k.sw["width"]), k.who.relay, assemble(dev, k.c.op, k.c.spec)
    fluxes, got = map(e -> meeting_flux(k, dev, e), (k.who.source, k.who.sink)), [0.0, 0.0]
    for j in 1:2
        e = (k.who.source, k.who.sink)[j]
        i, f = index(sys, e => 1), index(sys, r => 1)
        with_g(g) = with_params(dev, Dict{Any,Param}((k.gates[j], :g) => Param(Fixed(g), :freq)))
        way = sys.locals[r].Q[2, 1] * sys.locals[e].Q[1, 2]
        function angle_at(g)                                     # positive for a positive exchange, in any representation
            d = with_g(g)
            s = off!(k, gate!(step!(Schedule(), r, 0.0, T, fluxes[j]), k.gates[j], 0.0, T))
            U = propagator(hamiltonian(k, d, s, T), 0.0, T, 1)
            return asin(clamp(real(im * U[f, i] * conj(U[i, i] * way)) / abs(U[i, i] * way), -1, 1))
        end
        g0 = nominal(dev, k.gates[j], :g)
        g1, a0 = 1.2g0, angle_at(g0)
        for _ in 1:8                                             # the angle is nearly linear in g: a secant
            got[j] = angle_at(g1)
            abs(got[j] / theta[j] - 1) < 1e-5 && break
            g0, g1, a0 = g1, g1 + (theta[j] - got[j]) * (g1 - g0) / (got[j] - a0), got[j]
        end
        abs(got[j] / theta[j] - 1) < 1e-3 || error("the swap of $e with $r does not reach $(theta[j]) rad (it stays at $(got[j]))")
        dev = with_g(g1)
    end
    return dev, fluxes, got
end

"""The two swaps with their gaps, as one map."""
function swaps_map(k, dev, fluxes, sys)
    T, gap, r = Float64(k.sw["width"]), Float64(k.sw["gap"]), k.who.relay
    kw = (; slice = k.run["slice"], dt = k.run["dt"], still = true)
    rest = stretch(hamiltonian(k, dev, off!(k, Schedule()), 1.0), sys.c_ops, gap; kw...)
    M = Matrix{ComplexF64}(I, size(rest)...)
    for j in 1:2
        s = off!(k, gate!(step!(Schedule(), r, 0.0, T, fluxes[j]), k.gates[j], 0.0, T))
        M = rest * (stretch(hamiltonian(k, dev, s, T), sys.c_ops, T; kw...) * M)
    end
    return M
end

rest_map(k, dev, sys, T) = stretch(hamiltonian(k, dev, off!(k, Schedule()), 1.0), sys.c_ops, Float64(T);
                                   slice = k.run["slice"], dt = k.run["dt"], still = true)

function reset_map(k, dev, sys, freq, amp)
    T, p = Float64(k.rs["width"]), Float64(k.rs["phase"])
    s = off!(k, modulate!(Schedule(), k.who.relay, t -> amp * sin(2pi * (freq * t + p))))
    return stretch(hamiltonian(k, dev, s, T), sys.c_ops, T; slice = k.run["slice"], dt = k.run["dt"], still = false)
end

# ---------------------------------------------------------------------------
# The chain
# ---------------------------------------------------------------------------

"""The step map with the phase `phi` on the source at its end."""
function with_phase(k, sys, S, phi)
    z = diag(embed(sys, k.who.source, Diagonal(cis.(phi .* (0:length(sys.locals[k.who.source])-1)))))
    return vec(z * z') .* S
end

"""The state with `levels` excited, column-stacked."""
function start(sys, levels)
    D = size(sys.H0, 1)
    x, i = zeros(ComplexF64, D^2), index(sys, levels...)
    x[(i - 1) * D + i] = 1
    return x
end

"""Level numbers [element, step + 1] from the state `x`."""
function follow(sys, S, x, N)
    ops = [vec(transpose(Matrix(O))) for O in number_operators(sys)]
    P = zeros(length(ops), N + 1)
    for n in 0:N
        P[:, n+1] = [real(sum(o .* x)) for o in ops]
        n < N && (x = S * x)
    end
    return P
end

"""
    compensate(k, sys, S) -> phase

The phase per step that brings most of the source's excitation to the sink, as the scan of the experiment finds it. It
starts from the phase at which source and sink turn alike in one step.
"""
function compensate(k, sys, S)
    D, o = size(sys.H0, 1), index(sys)
    turn(e) = (i = index(sys, e => 1); angle(S[(o - 1) * D + i, (o - 1) * D + i]))
    phi, N, at = turn(k.who.sink) - turn(k.who.source), 22, findfirst(==(k.who.sink), sys.elements)
    gain(p) = sum(follow(sys, with_phase(k, sys, S, p), start(sys, (k.who.source => 1,)), N)[at, :])
    h = 0.15
    for _ in 1:4                                                 # the top of a parabola, four times finer each time
        a, b, c = gain(phi - h), gain(phi), gain(phi + h)
        phi += clamp(h * (a - c) / (2 * (a - 2b + c)), -h, h)
        h /= 4
    end
    return phi
end

"""
    leftover(k, dev, sys, M)

What the reset does to an excited relay. Relay and resonator are the dressed ones: that is what a readout sees once the
resonator is empty, and what the next swap finds. `amplitude`: what the relay keeps of its amplitude; `relay`, `resonator`:
populations after an excited relay; `through`: the amplitude relay -> resonator -> relay of two resets with nothing lost between.
"""
function leftover(k, dev, sys, M)
    D = size(sys.H0, 1)
    off = with_params(dev, Dict{Any,Param}((g, :g) => Param(Fixed(0.0), :freq) for g in k.gates))
    sp = diagonalize(assemble(off, k.c.op, k.c.spec))
    state(l...) = sp.V[:, dressed_index(sp, Dict{Symbol,Int}(l...))[1]]
    o, q, r = state(), state(k.who.relay => 1), state(k.who.resonator => 1)
    turned(a, b) = reshape(M * vec(a * b'), D, D)
    fromq, fromr, full = turned(q, o), turned(r, o), turned(q, q)
    return (; amplitude = dot(q, fromq * o), relay = real(dot(q, full * q)), resonator = real(dot(r, full * r)),
              through = dot(q, fromr * o) * dot(r, fromq * o))
end

"""
    loop(k, dev, sys, S) -> complex

How strongly the sink feeds back into the source, as the amplitude m that a relay emptied to m would need for it (a swap,
a reset that keeps m, the next swap). Zero in a one-way chain. Whatever makes the loop counts: the leftover of the reset, the
resonator, a coupling that is never off. Relay and resonator are eliminated from the amplitudes of one excitation.

From a population alone only `real(m)` and `abs(imag(m))` can be told; here the sign is known.
"""
function loop(k, dev, sys, S)
    D = size(sys.H0, 1)
    off = with_params(dev, Dict{Any,Param}((g, :g) => Param(Fixed(0.0), :freq) for g in k.gates))
    sp = diagonalize(assemble(off, k.c.op, k.c.spec))
    state(l...) = sp.V[:, dressed_index(sp, Dict{Symbol,Int}(l...))[1]]
    o, one_ = state(), [state(e => 1) for e in (k.who.source, k.who.sink, k.who.relay, k.who.resonator)]
    K = [dot(a, reshape(S * vec(b * o'), D, D) * o) for a in one_, b in one_]
    z = cis(angle(K[2, 2]))                                      # the turn of the sink in one step
    E = K[1:2, 1:2] + K[1:2, 3:4] * ((z * I - K[3:4, 3:4]) \ K[3:4, 1:2])
    return E[1, 2] / (z^2 * conj(E[2, 1]))                       # one way and back; free of the phases of the states
end

"""
P11 / P01 of the sink, both above the empty chain: over the window, each step weighted by what |01> keeps per step, and at
the end of a chain so long that only the slowest decay is left.
"""
function slow_weight(k, sys, S, P)
    at = findfirst(==(k.who.sink), sys.elements)
    a, b = P[1][at, :] .- P[4][at, :], P[2][at, :] .- P[4][at, :]
    keep = exp(sum((1:25) .* log.(b[2:26] ./ b[1])) / sum((1:25) .^ 2))
    w = k.run["window"][1]:k.run["window"][2]
    q, empty = keep .^ w, start(sys, ())
    far(l) = follow(sys, S, start(sys, l) .- empty, 100)[at, end]
    limit = far((k.who.source => 1, k.who.sink => 1)) / far((k.who.sink => 1,))
    return sum(q .* a[w.+1]) / sum(q .* b[w.+1]), limit, keep
end

"""Everything at one point of the sweep; `memo` keeps maps that do not change from point to point."""
function run_point(k, values, memo, lock_)
    v = Dict(first(s) => x for (s, x) in zip(k.sweeps, values))
    ratio = get(v, "swap.ratio", nothing)
    theta = (ratio === nothing ? Float64(k.sw["theta_first"]) : k.sw["theta_second"] * sqrt(ratio), Float64(k.sw["theta_second"]))
    keep(f, key) = lock(() -> get!(f, memo, key), lock_)
    dev, fluxes, got, sys, A = keep((:swaps, theta)) do
        d, f, g = set_swaps(k, k.c.device, theta)
        s = assemble(d, k.c.op, k.c.spec; dissipation = true)
        (d, f, g, s, swaps_map(k, d, f, s))
    end
    # with the switched couplings off, the reset and the rest do not know the angles
    freq, amp, after = get(v, "reset.freq", k.rs["freq"]), get(v, "reset.flux_amp", k.rs["flux_amp"]), get(v, "reset.after", k.rs["after"])
    B = haskey(v, "reset.freq") || haskey(v, "reset.flux_amp") ? reset_map(k, dev, sys, freq, amp) :
        keep(() -> reset_map(k, dev, sys, freq, amp), (:reset, freq, amp))
    C = keep(() -> rest_map(k, dev, sys, after + k.st["extra"]), (:rest, after))
    S0 = C * (B * A)
    phi = compensate(k, sys, S0) + k.run["phase_error"]
    S = with_phase(k, sys, S0, phi)
    P = [follow(sys, S, start(sys, l), k.run["steps"]) for l in ((k.who.source => 1, k.who.sink => 1), (k.who.sink => 1,), (k.who.source => 1,), ())]
    ws, limit, kept = slow_weight(k, sys, S, P)
    return (; P, ws, limit, kept, phi, theta = got, left = leftover(k, dev, sys, B), loop = loop(k, dev, sys, S), sys, fluxes,
              strength = [nominal(dev, g, :g) for g in k.gates])
end

function run_case(dir)
    k = read_case(dir)
    grid = vec(collect(Iterators.product((last(s) for s in k.sweeps)...)))
    memo, lock_ = Dict{Any,Any}(), ReentrantLock()
    rs = Vector{Any}(undef, length(grid))
    old = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        rs[1] = run_point(k, grid[1], memo, lock_)              # fills the memo before the threads start
        Threads.@threads for i in 2:length(grid)
            rs[i] = run_point(k, grid[i], memo, lock_)
        end
    finally
        BLAS.set_num_threads(old)
    end
    names = rs[1].sys.elements
    shape = Tuple(length(last(s)) for s in k.sweeps)
    over(f) = reshape([f(r) for r in rs], shape)
    order = [findfirst(==(e), names) for e in (k.who.source, k.who.relay, k.who.sink, k.who.resonator)]
    pops = zeros(k.run["steps"] + 1, 4, 4, length(rs))
    for (i, r) in enumerate(rs), p in 1:4
        pops[:, :, p, i] = permutedims(r.P[p][order, :])
    end
    back(r) = sum(r.P[2][order[1], 6:21] .- r.P[4][order[1], 6:21]) / 16                   # steps 5 to 20
    s = k.sw; T = 2 * (s["width"] + s["gap"]) + k.rs["width"] + k.rs["after"] + k.st["extra"]
    data = Dict{String,Any}(
        "population" => (reshape(pops, size(pops)[1:3]..., shape...), ""),          # step x element x prepared (x sweeps)
        "elements" => (string.(collect(values(k.who)))[[1, 2, 3, 4]], ""), "prepared" => (collect(PREPARED), ""),
        "w_s" => (over(r -> r.ws), ""), "w_s_limit" => (over(r -> r.limit), ""), "sink_keep" => (over(r -> r.kept), ""),
        "source_from_sink" => (over(back), ""), "phase" => (over(r -> r.phi), "rad"),
        "theta_first" => (over(r -> r.theta[1]), "rad"), "theta_second" => (over(r -> r.theta[2]), "rad"),
        "left_amplitude_re" => (over(r -> real(r.left.amplitude)), ""), "left_amplitude_im" => (over(r -> imag(r.left.amplitude)), ""),
        "left_relay" => (over(r -> r.left.relay), ""), "left_resonator" => (over(r -> r.left.resonator), ""),
        "through_resonator_re" => (over(r -> real(r.left.through)), ""),
        "through_resonator_im" => (over(r -> imag(r.left.through)), ""),
        "loop_re" => (over(r -> real(r.loop)), ""), "loop_im" => (over(r -> imag(r.loop)), ""),
        "relay_flux" => (collect(rs[1].fluxes), "Phi0"), "strength" => (rs[1].strength, "GHz"))
    attrs = Dict{String,Any}("step_ns" => T, "window" => join(k.run["window"], "-"))
    for (i, (p, x)) in enumerate(k.sweeps)
        data["sweep$i"] = (x, p == "reset.freq" ? "GHz" : p == "reset.flux_amp" ? "Phi0" : p == "reset.after" ? "ns" : "")
        attrs["sweep$(i)_parameter"] = p
    end
    out = write_result(results_path(k.c), case_provenance(k.c), data; attrs)
    println("trotter_chain: $(length(rs)) chain(s) of $(k.run["steps"]) steps of $T ns -> ", out)
    r = rs[1]
    println("  first: angles ", join(round.(r.theta; digits = 4), " / "), "; the reset leaves ", round(100 * r.left.relay; digits = 2),
            " % in the relay; w_s ", round(r.ws; digits = 3), " in steps ", attrs["window"], ", ", round(r.limit; digits = 3), " in the end")
    return out
end

end # module TrotterChain
