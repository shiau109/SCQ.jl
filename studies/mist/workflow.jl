# Measurement-induced state transitions (MIST). The readout field is a classical amplitude alpha(t),
# so the transmon sees H_q + 2 g |alpha(t)| cos(2pi f_d t) Q. Two stages (see WORKFLOW.md):
#
#   1. Floquet basis: the modes of the driven transmon on a grid of drive amplitudes, for every ng.
#   2. Projection sweep: evolve |0> and |1> under the real alpha(t), and project onto those modes.
#
# The stages are cached separately, because most changes (pulse, times) leave the basis valid.

module MIST

using SCQ, LinearAlgebra
using QuantumToolbox: Qobj, QobjEvo, sesolve

include(joinpath(@__DIR__, "storage.jl"))
using .MISTStorage

export run_case, read_case

# ---------------------------------------------------------------------------
# The case
# ---------------------------------------------------------------------------

function read_case(dir)
    c = open_case(dir; sections = ("mist", "floquet", "pulse", "photons", "field", "time", "sweep"))
    m = section(c, "mist"; required = ("qubit", "resonator", "f_drive"))
    fl = section(c, "floquet"; required = ("amp_step",), optional = ("reference",))
    tm = section(c, "time"; required = ("stop", "period_multiplier"))
    q, r, f_d = Symbol(m["qubit"]), Symbol(m["resonator"]), Float64(m["f_drive"])
    refs = sort(String.(vcat(get(fl, "reference", "adiabatic"))))
    all(in(SCQ.Floquet.REFERENCES), refs) || throw(ArgumentError("[floquet] reference: unknown name in $refs"))
    mult = tm["period_multiplier"]
    # Floquet modes are those of U(T, 0): the projection holds at whole periods only
    mult isa Integer && mult > 0 || throw(ArgumentError("[time] period_multiplier must be a positive integer"))
    times = collect(0:mult/f_d:Float64(tm["stop"]))

    haskey(c.task, "pulse") && haskey(c.task, "photons") && throw(ArgumentError("give [pulse] or [photons], not both"))
    pulse = haskey(c.task, "pulse") ? (p = section(c, "pulse"; required = ("shape", "Du"), optional = ("ti", "first", "third", "phase_correction"));
        Pulse(p["shape"]; (Symbol(k) => v for (k, v) in p if k != "shape")...)) : nothing
    photons = haskey(c.task, "photons") ? section(c, "photons"; required = ("Du",), optional = ("ti", "rise", "slope")) : nothing
    photons === nothing || !(haskey(photons, "rise") && haskey(photons, "slope")) || throw(ArgumentError("[photons]: give rise or slope, not both"))
    points, mode, policy = read_sweep(c, photons === nothing ? "eps" : "photons")

    # What the resonator does: from the twin, unless the task states a measured value.
    fi = section(c, "field"; optional = ("f_r", "chi", "kappa"))
    pair() = diagonalize(assemble(c.device, c.op, ModelSpec(Dict(q => c.spec.reps[q], r => c.spec.reps[r]))))
    need = photons === nothing && !(haskey(fi, "f_r") && haskey(fi, "chi"))
    sp = need ? pair() : nothing
    f_r = Float64(get(() -> need ? predict(sp, :f_r, r) : NaN, fi, "f_r"))
    chi = Float64(get(() -> need ? predict(sp, :chi, [q, r]) : NaN, fi, "chi"))
    kappa = Float64(get(() -> photons === nothing ? nominal(c.device, r, :kappa_int) + nominal(c.device, r, :kappa_ext) : NaN, fi, "kappa"))
    gs = [nominal(c.device, k, :g) for k in coupling_names(c.device) if Set(c.device.couplings[k].between) == Set((q, r))]
    length(gs) == 1 || throw(ArgumentError("expected one coupling between $q and $r, found $(length(gs))"))
    return (; c, q, r, f_d, g = gs[1], refs, amp_step = Float64(fl["amp_step"]), times, pulse, photons, f_r, chi, kappa,
            points, mode, policy, spec = ModelSpec(Dict(q => c.spec.reps[q])), prov = case_provenance(c), out = output_dir(c))
end

"""The sweep as a list of points: `(ng, eps | photons, ng_idx, level_idx)` or `(ng, eps | photons, point_idx)`."""
function read_sweep(c, level)
    s = section(c, "sweep"; required = ("mode",), optional = ("overwrite", "grid", "list"))
    mode, policy = s["mode"], get(s, "overwrite", "ask")
    policy in SCQ.Store.POLICIES || throw(ArgumentError("[sweep] overwrite must be $(join(SCQ.Store.POLICIES, ", "))"))
    L = Symbol(level)
    check(x) = x >= 0 || throw(ArgumentError("[sweep] $level must be >= 0, got $x"))
    if mode == "grid"
        g = check_keys(get(s, "grid", Dict()), "[sweep.grid]"; required = ("ng", level))
        ngs, ls = axis(g["ng"], "ng"), axis(g[level], level)
        foreach(check, ls)
        pts = [(; :ng => n, L => l, :ng_idx => i, :level_idx => j) for (i, n) in enumerate(ngs) for (j, l) in enumerate(ls)]
    elseif mode == "list"
        pts = map(enumerate(get(s, "list", []))) do (i, p)
            check_keys(p, "[[sweep.list]] $i"; required = ("ng", level))
            check(p[level])
            (; :ng => Float64(p["ng"]), L => Float64(p[level]), :point_idx => i)
        end
        isempty(pts) && throw(ArgumentError("[sweep] mode = \"list\" needs [[sweep.list]] entries"))
    else
        throw(ArgumentError("[sweep] mode must be grid or list, got $(repr(mode))"))
    end
    return pts, mode, policy
end

# ---------------------------------------------------------------------------
# Field and amplitude
# ---------------------------------------------------------------------------

"""`(alpha_0, alpha_1, edges)`: the field with the qubit in |0> and in |1>, and the times where it jumps."""
function fields(k, p)
    if k.photons !== nothing
        h = k.photons
        rise = haskey(h, "slope") ? p.photons / h["slope"] : get(h, "rise", 0.0)
        a, e = square_photons(p.photons; ti = get(h, "ti", 0.0), Du = h["Du"], rise)
        return a, a, e
    end
    d0 = k.f_r - k.f_d
    d1 = d0 - 2k.chi                              # chi = (f_r(0) - f_r(1)) / 2
    k.pulse === nothing && return constant_field(d0, k.kappa, p.eps), constant_field(d1, k.kappa, p.eps), Float64[]
    return pulsed_field(d0, k.kappa, p.eps, k.pulse)[1], pulsed_field(d1, k.kappa, p.eps, k.pulse)[1], field_edges(k.pulse)
end

"""The largest drive amplitude `2 g |alpha|` (GHz) a point reaches at the sampled times or at a jump."""
function max_amp(k, p)
    a0, a1, edges = fields(k, p)
    ts = vcat(k.times, filter(t -> 0 <= t <= k.times[end], edges))
    return 2k.g * max(maximum(t -> abs(a0(t)), ts), maximum(t -> abs(a1(t)), ts))
end

"""0 : step : the first point at or above `top`, so that every amplitude is within half a step of the grid."""
amp_grid(top, step) = collect(range(0.0; step, length = top <= 0 ? 1 : ceil(Int, top / step - 1e-9) + 1))

# ---------------------------------------------------------------------------
# Hashes: what each file depends on
# ---------------------------------------------------------------------------

# The rule that names the modes (SCQ.Floquet.track), part of both hashes: a file from before the rule
# may give one mode to two states and must not be reused. Change it whenever that rule changes.
const LABEL_RULE = "one mode per state, largest overlap first; Schur modes"

qubit_at(k, ng) = assemble(k.c.device, at_point(k.c.op, k.q; ng), k.spec)

"""A Floquet file depends on the transmon, its model, the drive frequency and the amplitudes; nothing else."""
function floquet_hash(k, ngs, amps)
    pars = local_model(k.c.device, k.q, resolve(k.c.device, at_point(k.c.op, k.q; ng = 0.0)), k.spec.reps[k.q]).params
    return params_hash(pars[:Ec], pars[:Ej], k.spec, k.f_d, k.refs, LABEL_RULE, ngs, amps)
end

"""A result file depends on everything."""
result_hash(k) = params_hash(k.c.device, k.c.version, k.spec, k.f_d, k.g, k.f_r, k.chi, k.kappa, k.refs, LABEL_RULE, k.amp_step, k.times,
    k.pulse === nothing ? nothing : [string(getfield(k.pulse, n)) for n in fieldnames(Pulse)], k.photons,
    [collect(values(p)) for p in k.points], RELTOL, ABSTOL)

# ---------------------------------------------------------------------------
# Stage 1: Floquet basis
# ---------------------------------------------------------------------------

function floquet_entry(k, ng, amps)
    sys = qubit_at(k, ng)
    b = floquet_basis(sys.H0, sys.locals[k.q].Q, k.f_d, amps)
    id = Matrix{ComplexF64}(I, size(sys.H0)...)
    return (; ng, basis = b, labels = Dict(r => track(b, id; reference = r) for r in k.refs))
end

"""
The basis of every point, as `point -> entry`. Grid mode: one file on one amplitude grid. List mode:
one file per point, on the amplitudes that point needs.
"""
function floquet_stage(k)
    log(x...) = println("[floquet] ", x...)
    function load(path, ngs, amps)
        data = read_floquet(path).per_ng
        have = first(data).basis.amps
        have == amps || @warn "kept $path: it is on another amplitude grid (top $(have[end]), this run wants $(amps[end]) GHz); overwrite = \"force\" rebuilds it"
        return data
    end
    if k.mode == "grid"
        path, ngs = grid_paths(k.out).floquet, unique(p.ng for p in k.points)
        amps = amp_grid(maximum(p -> max_amp(k, p), k.points), k.amp_step)
        h = floquet_hash(k, ngs, amps)
        if isempty(plan_writes([(path, h)], k.policy))
            log("reusing ", path)
            data = load(path, ngs, amps)
        else
            log("$(length(ngs)) ng x $(length(amps)) amplitudes up to $(round(amps[end]; sigdigits = 5)) GHz")
            data = [floquet_entry(k, ng, amps) for ng in ngs]
            write_floquet(path, k.prov, h, data)
        end
        at = Dict(e.ng => e for e in data)
        return p -> at[p.ng]
    end
    amps = [amp_grid(max_amp(k, p), k.amp_step) for p in k.points]
    files = [(point_paths(k.out, p).floquet, floquet_hash(k, [p.ng], a)) for (p, a) in zip(k.points, amps)]
    todo = plan_writes(files, k.policy)
    entries = map(zip(k.points, amps, files)) do (p, a, (path, h))
        path in todo || (log("reusing ", path); return only(load(path, [p.ng], a)))
        log("point $(p.point_idx): ng = $(p.ng), $(length(a)) amplitudes")
        e = floquet_entry(k, p.ng, a)
        write_floquet(path, k.prov, h, [e])
        return e
    end
    return p -> entries[p.point_idx]
end

# ---------------------------------------------------------------------------
# Stage 2: evolution and projection
# ---------------------------------------------------------------------------

# The solver's tolerances. The defaults (reltol 1e-6) let the norm of |1> drift by 2e-3 over
# 8000 ns of a 5 GHz drive.
const RELTOL, ABSTOL = 1e-9, 1e-11

"""States (time x level) of the transmon prepared in level `s` under the field `alpha`."""
function evolve_driven(k, sys, s, alpha, edges)
    X = Qobj(Matrix{ComplexF64}(sys.locals[k.q].Q))
    w, A = 2pi * k.f_d, 2pi * 2k.g
    H = QobjEvo((Qobj(sys.H0), (X, (p, t) -> A * abs(alpha(t)) * cos(w * t))))
    psi = zeros(ComplexF64, size(sys.H0, 1))
    psi[s+1] = 1
    stops = filter(t -> 0 < t < k.times[end], edges)
    sol = sesolve(H, Qobj(psi), k.times; progress_bar = Val(false), maxiters = 10^8, tstops = stops,
                  reltol = RELTOL, abstol = ABSTOL)
    return permutedims(reduce(hcat, (x.data for x in sol.states)))
end

"""Population of every tracked mode at every time, on the nearest amplitude of the grid."""
function project(k, entry, labels, states, alpha)
    out = zeros(length(k.times), size(labels, 2))
    for (i, t) in enumerate(k.times)
        j = nearest_slice(entry.basis.amps, 2k.g * abs(alpha(t)))
        for m in axes(labels, 2)
            out[i, m] = abs2(dot(view(entry.basis.modes, j, labels[j, m], :), view(states, i, :)))
        end
    end
    return out
end

function run_point(k, p, entry)
    sys = qubit_at(k, p.ng)
    a0, a1, edges = fields(k, p)
    alpha = [a0, a1]
    states = [evolve_driven(k, sys, s, alpha[s+1], edges) for s in 0:1]
    pops = [Dict(r => project(k, entry, entry.labels[r], states[s+1], alpha[s+1]) for r in k.refs) for s in 0:1]
    return (; states, pops, alpha = [ComplexF64.(a.(k.times)) for a in alpha])
end

function threaded(f, n)
    if Threads.nthreads() == 1 || n == 1
        return foreach(f, 1:n)
    end
    blas = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        Threads.@threads for i in 1:n
            f(i)
        end
    finally
        BLAS.set_num_threads(blas)
    end
end

function sweep_stage(k, basis_of)
    h, pts, io = result_hash(k), k.points, ReentrantLock()            # HDF5 is not thread safe
    if k.mode == "grid"
        path = grid_paths(k.out).summary
        files = vcat([(grid_point_path(k.out, p), h) for p in pts], [(path, h)])
        todo = plan_writes(files, k.policy)
        path in todo || (println("[sweep] reusing ", path); return path)
        ngs, L = unique(p.ng for p in pts), level_of(pts[1])
        ls = unique(getproperty(p, L) for p in pts)
        nm = length(qubit_at(k, ngs[1]).locals[k.q])
        pops = [Dict(r => zeros(length(ngs), length(ls), length(k.times), nm) for r in k.refs) for _ in 1:2]
        n_bar = [zeros(length(ngs), length(ls), length(k.times)) for _ in 1:2]
        println("[sweep] $(length(pts)) points on $(Threads.nthreads()) thread(s)")
        threaded(length(pts)) do i
            p = pts[i]
            x = run_point(k, p, basis_of(p))
            for s in 1:2
                n_bar[s][p.ng_idx, p.level_idx, :] = abs2.(x.alpha[s])
                foreach(r -> pops[s][r][p.ng_idx, p.level_idx, :, :] = x.pops[s][r], k.refs)
            end
            q = grid_point_path(k.out, p)
            q in todo && lock(() -> write_evolution(q, k.prov, h, p, k.f_d, k.times, x.states, x.alpha), io)
        end
        return write_summary(path, k.prov, h, k.f_d, ngs, L, ls, k.times, pops, n_bar)
    end
    paths = [point_paths(k.out, p) for p in pts]
    # A list point depends on itself, not on the other entries of the list.
    hs = [params_hash(result_hash(merge(k, (; points = [merge(p, (; point_idx = 1))])))) for p in pts]
    todo = plan_writes([(f, hs[i]) for i in eachindex(pts) for f in (paths[i].evolution, paths[i].populations)], k.policy)
    run = [i for i in eachindex(pts) if paths[i].evolution in todo || paths[i].populations in todo]
    println("[sweep] $(length(run)) of $(length(pts)) points to compute on $(Threads.nthreads()) thread(s)")
    threaded(length(run)) do n
        i = run[n]
        x = run_point(k, pts[i], basis_of(pts[i]))
        lock(io) do
            paths[i].evolution in todo && write_evolution(paths[i].evolution, k.prov, hs[i], pts[i], k.f_d, k.times, x.states, x.alpha)
            paths[i].populations in todo && write_populations(paths[i].populations, k.prov, hs[i], pts[i], k.f_d, k.times, x.pops, [abs2.(a) for a in x.alpha])
        end
    end
    return joinpath(k.out, "list")
end

function run_case(dir)
    k = read_case(dir)
    println("MIST: $(length(k.points)) point(s), $(length(k.times)) times up to $(round(k.times[end]; digits = 1)) ns; ",
            k.photons !== nothing ? "given photon number" :
            "f_r(0) - f_drive = $(round(1e6 * (k.f_r - k.f_d); digits = 1)) kHz, chi = $(round(1e6 * k.chi; digits = 1)) kHz, kappa = $(round(1e6 * k.kappa; digits = 1)) kHz")
    out = sweep_stage(k, floquet_stage(k))
    println("-> ", out)
    return out
end

end # module MIST
