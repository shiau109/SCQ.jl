"""
    Dynamics

Time evolution of the modelled chip while its flux and its couplings change.

The Hamiltonian is the one `assemble` gives at every instant, written in the
instantaneous eigenbasis of each element:

    H(t) / 2pi = sum_e H_e(Phi_e(t)) + sum_c s_c(t) g_c Q_A(Phi_A(t)) Q_B(Phi_B(t))

So a flux pulse moves the frequency, the anharmonicity and the coupling
strength g01 together, as on the chip. What is left out is the term that
mixes the levels of ONE element while its flux moves (proportional to
dPhi/dt): the flux must be slow against the element's own frequency.

A `Schedule` says what moves. The evolution is in the lab frame with the full
charge coupling, i.e. without a rotating-wave approximation.
"""
module Dynamics

using LinearAlgebra, SparseArrays
using QuantumToolbox: Qobj, QobjEvo, sesolve, mesolve
using ..Params
using ..Devices
using ..Controls
using ..Models
using ..Observables
import ..Models: _embed, _charge_eigen, _ej

export Schedule, gate!, step!, modulate!, flux_for, anchor, f01_excursion, TimeModel, time_model, evolve, Evolution,
       number_operators, level_projectors

# ---------------------------------------------------------------------------
# Schedule
# ---------------------------------------------------------------------------

"""
    Schedule()

What changes in time, on top of an operating point:

- `gate!(s, :q1_c, t_on, t_off)`: a coupling that is on only in its windows;
- `step!(s, :q1, t_on, t_off, flux)`: an element's flux (Phi0) in a window;
- `modulate!(s, :q1, delta)`: a flux `delta(t)` (Phi0) added at all times.

Windows are half open, `t_on <= t < t_off`.
"""
struct Schedule
    gates::Dict{Symbol,Vector{Tuple{Float64,Float64}}}
    steps::Dict{Symbol,Vector{Tuple{Float64,Float64,Float64}}}
    added::Dict{Symbol,Vector{Any}}
end
Schedule() = Schedule(Dict(), Dict(), Dict())

function _window(t_on, t_off)
    t_on < t_off || throw(ArgumentError("a window needs t_on < t_off, got $t_on and $t_off"))
    return Float64(t_on), Float64(t_off)
end

function gate!(s::Schedule, coupling::Symbol, t_on::Real, t_off::Real)
    push!(get!(s.gates, coupling, []), _window(t_on, t_off))
    return s
end

function step!(s::Schedule, e::Symbol, t_on::Real, t_off::Real, flux::Real)
    a, b = _window(t_on, t_off)
    w = get!(s.steps, e, [])
    any(x -> a < x[2] && x[1] < b, w) && throw(ArgumentError("two flux steps of $e overlap at t = $a"))
    push!(w, (a, b, Float64(flux)))
    return s
end

function modulate!(s::Schedule, e::Symbol, delta)
    push!(get!(s.added, e, []), delta)
    return s
end

"""The flux of a moving element as a function of time."""
function _flux_of_t(s::Schedule, e::Symbol, idle::Float64)
    steps, added = get(s.steps, e, []), get(s.added, e, [])
    return function (t)
        phi = idle
        for (a, b, v) in steps
            a <= t < b && (phi = v; break)
        end
        for d in added
            phi += d(t)
        end
        return phi
    end
end

_edges(s::Schedule) = sort!(unique(vcat(Float64[], (Float64[x[1], x[2]]
    for d in (s.gates, s.steps) for w in values(d) for x in w)...)))

_at_flux(d, e, phi, charge) = resolve(d, OpPoint(Dict{Symbol,Any}(e => Dict(:flux => phi, :ng => charge))))

"""
    flux_for(device, op, e, f01; ncut = 20) -> Phi0

The flux at which the bare element `e` has the transition `f01` (GHz). Of the
many solutions it returns the one nearest to the flux at `op`.
"""
function flux_for(d::Device, op::OpPoint, e::Symbol, f01::Real; ncut::Int = 20)
    element(d, e).type == "tunable_transmon" ||
        throw(ArgumentError("$e is a $(element(d, e).type): its frequency cannot be tuned"))
    pp = resolve(d, op)
    charge, here = ng(pp, e), flux(pp, e)
    # energies only: at half a flux quantum of a symmetric SQUID Ej is 0, and no model applies
    f(phi) = (v = _charge_eigen(nominal(d, e, :Ec), _ej(d, e, _at_flux(d, e, phi, charge)), charge, ncut, 2)[1]; v[2] - v[1])
    top, bottom = f(0.0), f(0.5)
    bottom <= f01 <= top || throw(ArgumentError(
        "$e cannot reach $f01 GHz: it tunes from $(round(bottom; digits = 4)) to $(round(top; digits = 4)) GHz"))
    lo, hi = 0.0, 0.5                       # f falls monotonically from 0 to 1/2
    for _ in 1:60
        mid = (lo + hi) / 2
        f(mid) > f01 ? (lo = mid) : (hi = mid)
    end
    phi = (lo + hi) / 2
    candidates = [round(here) + n + s * phi for n in -1:1 for s in (1, -1)]    # 0 <-> +phi when both are as near
    return candidates[argmin(abs.(candidates .- here))]
end

"""
    anchor(device, op, spec, f01; by = Dict()) -> (device, changes)

The device moved so that, at `op` and in the model `spec`, each element's dressed
f01 is the measured one (`f01 = Dict(:q1 => 4.8016)`, GHz). A version is weeks or a
bias change old and a chip drifts by more than a gate forgives; and a model of a
pair without its resonators needs the shift they cause.

`by` says which parameter takes it up: `:Ej` (default; the `Ej_max` of a tunable
transmon) or `:flux_offset`, for an element whose standing flux is what is in
doubt. The flux solution nearest to the present one is taken.

Nothing is written: this is a device for one question, not a version. `changes`
lists `(element, parameter, from, to, sigma, missed)`, `missed` being how far off
the f01 was (GHz) and `sigma` the parameter's own uncertainty.
"""
function anchor(d::Device, op::OpPoint, spec::ModelSpec, f01::AbstractDict; by::AbstractDict = Dict{Symbol,Symbol}())
    bad = setdiff(keys(by), keys(f01))
    isempty(bad) || throw(ArgumentError("anchor: `by` names $(join(bad, ", ")), which has no f01"))
    param_of = Dict{Symbol,Symbol}()
    for e in keys(f01)
        type, how = element(d, e).type, get(by, e, :Ej)
        type in ("transmon", "tunable_transmon") || throw(ArgumentError("anchor: $e is a $type"))
        haskey(spec.reps, e) || throw(ArgumentError("anchor: $e is not in the model"))
        how in (:Ej, :flux_offset) || throw(ArgumentError("anchor: $e by $how; use :Ej or :flux_offset"))
        how == :flux_offset && type == "transmon" && throw(ArgumentError("anchor: $e has no flux"))
        param_of[e] = how == :flux_offset ? how : type == "transmon" ? :Ej : :Ej_max
    end
    dev, first_miss = d, nothing
    for _ in 1:60
        sp = diagonalize(assemble(dev, op, spec))
        miss = Dict(e => f - predict(sp, :f01, e) for (e, f) in f01)
        first_miss === nothing && (first_miss = miss)
        maximum(abs, values(miss)) < 1e-10 && return dev, [(element = e, parameter = q,
            from = nominal(d, e, q), to = nominal(dev, e, q), sigma = spread(param(d, e, q)), missed = first_miss[e])
            for (e, q) in sort!(collect(param_of))]
        dev = with_params(dev, Dict{Any,Param}(
            (e, q) => (p = param(dev, e, q); Param(Fixed(_shifted(dev, op, e, q, miss[e])), p.kind; source = "anchor", scope = p.scope))
            for (e, q) in param_of))
    end
    error("anchor did not converge")
end

"""The value of `q` that moves the bare f01 of `e` by `df`."""
function _shifted(d, op, e, q, df)
    pp = resolve(d, op)
    f(Ej) = (v = _charge_eigen(nominal(d, e, :Ec), Ej, ng(pp, e), 20, 2)[1]; v[2] - v[1])
    Ej = _ej(d, e, pp)
    goal = f(Ej) + df
    q == :flux_offset && return nominal(d, e, q) + flux_for(d, op, e, goal) - flux(pp, e)
    s = 1.0
    for _ in 1:20                             # f01 + Ec is close to a square root of Ej: Newton in its square
        Ec = nominal(d, e, :Ec)
        s *= ((goal + Ec) / (f(s * Ej) + Ec))^2
    end
    return s * nominal(d, e, q)
end

"""
    f01_excursion(device, op, e, amp, shape) -> delta(t)

The flux change (for `modulate!`) that moves the bare `f01` of `e` by
`amp * shape(t)` GHz, with `|shape| <= 1`. The frequency then follows `shape`
exactly; the flux does not.
"""
function f01_excursion(d::Device, op::OpPoint, e::Symbol, amp::Real, shape)
    here = flux(resolve(d, op), e)
    f0 = local_model(d, e, resolve(d, op), Charge(20, 2)).E[2]
    n, a = 100, abs(amp) * 1.001
    h = 2a / n
    grid = [f0 - a + (k - 1) * h for k in 0:n+2]
    T = Table(grid[1], h, [flux_for(d, op, e, f) - here for f in grid])
    return t -> T(f0 + amp * shape(t))
end

# ---------------------------------------------------------------------------
# Levels of a moving element against flux
# ---------------------------------------------------------------------------

"""Values on a uniform flux grid with cubic (Catmull-Rom) interpolation."""
struct Table
    x0::Float64
    h::Float64
    y::Vector{Float64}
end

function (T::Table)(x)
    u = (x - T.x0) / T.h
    i = clamp(floor(Int, u), 1, length(T.y) - 3)
    f = u - i
    a, b, c, d = T.y[i], T.y[i+1], T.y[i+2], T.y[i+3]
    return b + f * ((c - a) + f * ((2a - 5b + 4c - d) + f * (3(b - c) + d - a))) / 2
end

const _NODES = 400

"""Level energies and charge elements (i <= j) of `e` as functions of flux over [lo, hi]."""
function _tables(d::Device, op::OpPoint, e::Symbol, rep, charge, lo, hi)
    pad = max(hi - lo, 1e-3) * 1e-3
    lo, hi = lo - pad, hi + pad
    h = (hi - lo) / _NODES
    grid = [lo + (k - 1) * h for k in 0:_NODES+2]
    ms = [local_model(d, e, _at_flux(d, e, x, charge), rep)
          for x in grid]
    k = length(ms[1])
    E = [Table(grid[1], h, [m.E[j] for m in ms]) for j in 2:k]
    Q = Tuple{Int,Int,ComplexF64,Table}[]
    for j in 1:k, i in 1:j
        v = [m.Q[i, j] for m in ms]
        maximum(abs, v) > 1e-12 || continue
        phase = v[argmax(abs.(v))]; phase /= abs(phase)          # 1, or i for a Duffing model
        push!(Q, (i, j, phase, Table(grid[1], h, real.(v ./ phase))))
    end
    return E, Q
end

# ---------------------------------------------------------------------------
# H(t)
# ---------------------------------------------------------------------------

"""
    TimeModel

`sys` (the `System` at the operating point, t-independent part included),
`H` (the `QobjEvo`, rad/ns), `flux` (each moving element's flux against time)
and `stops` (times the solver must not step across).
"""
struct TimeModel
    sys::System
    H::Any
    flux::Dict{Symbol,Function}
    stops::Vector{Float64}
end

_sp(A) = sparse(Matrix{ComplexF64}(A))

"""
    time_model(device, op, spec, schedule, times; dissipation = false) -> TimeModel

Assemble `H(t)` for `times[1] <= t <= times[end]`.
"""
function time_model(d::Device, op::OpPoint, spec::ModelSpec, s::Schedule, times::AbstractVector;
                    dissipation::Bool = false)
    sys = assemble(d, op, spec; dissipation)
    pos = Dict(e => k for (k, e) in enumerate(sys.elements))
    moving = sort!(unique(vcat(collect(keys(s.steps)), collect(keys(s.added)))))
    for e in moving
        haskey(pos, e) || throw(ArgumentError("the schedule moves $e, which is not in the model"))
        element(d, e).type == "tunable_transmon" ||
            throw(ArgumentError("the schedule moves $e, a $(element(d, e).type) without a flux"))
    end
    for c in keys(s.gates)
        c in sys.couplings || throw(ArgumentError("the schedule gates $c, which is not a coupling in the model"))
    end

    # each moving element: flux(t) and its tables over the range it visits
    phi = Dict{Symbol,Function}()
    tab = Dict{Symbol,Any}()
    grid = range(first(times), last(times); length = max(20 * length(times), 2000))
    for e in moving
        f = _flux_of_t(s, e, flux(sys.point, e))
        phi[e] = f
        lo, hi = extrema(f, grid)
        tab[e] = _tables(d, op, e, spec.reps[e], ng(sys.point, e), lo, hi)
    end

    dims = sys.dims
    D = prod(dims)
    H0 = spzeros(ComplexF64, D, D)
    terms = Tuple{SparseMatrixCSC{ComplexF64,Int},Function}[]
    unit(k, i, j) = (A = zeros(ComplexF64, dims[k], dims[k]); A[i, j] = 1; A)

    for e in sys.elements
        k = pos[e]
        if e in moving
            f = phi[e]
            for (j, T) in enumerate(tab[e][1])
                push!(terms, (_sp(_embed(dims, Dict(k => unit(k, j + 1, j + 1)))), t -> 2pi * T(f(t))))
            end
        else
            H0 += 2pi .* _sp(_embed(dims, Dict(k => Diagonal(ComplexF64.(sys.locals[e].E)))))
        end
    end

    # One charge operator as a list of (matrix, coefficient of t or nothing).
    function charge_parts(e)
        e in moving || return Any[(sys.locals[e].Q, nothing)]
        k, f = pos[e], phi[e]
        part(i, j, phase, T) = (A = phase .* unit(k, i, j); (i == j ? A : A + A', t -> T(f(t))))
        return Any[part(q...) for q in tab[e][2]]
    end
    for c in sys.couplings
        a, b = d.couplings[c].between
        g = 2pi * nominal(d, c, :g)
        windows = get(s.gates, c, nothing)
        on = windows === nothing ? nothing : t -> any(w -> w[1] <= t < w[2], windows)
        for (A, ca) in charge_parts(a), (B, cb) in charge_parts(b)
            op2 = g .* _sp(_embed(dims, Dict(pos[a] => A, pos[b] => B)))
            if on === nothing && ca === nothing && cb === nothing
                H0 += op2
            else
                push!(terms, (op2, t -> (on === nothing || on(t)) ?
                    (ca === nothing ? 1.0 : ca(t)) * (cb === nothing ? 1.0 : cb(t)) : 0.0))
            end
        end
    end
    H = isempty(terms) ? QobjEvo(Qobj(H0)) :
        QobjEvo((Qobj(H0), ((Qobj(A), (p, t) -> c(t)) for (A, c) in terms)...))
    stops = filter(t -> first(times) < t < last(times), _edges(s))
    return TimeModel(sys, H, phi, stops)
end

# ---------------------------------------------------------------------------
# Solving
# ---------------------------------------------------------------------------

"""The level number of every element, in `sys.elements` order."""
number_operators(sys::System) = [_sp(embed(sys, e, Diagonal(ComplexF64.(0:length(sys.locals[e])-1))))
                                 for e in sys.elements]

"""
    level_projectors(sys) -> (operators, labels)

The projector on every product state; a label lists the levels in
`sys.elements` order, e.g. `"100"`.
"""
function level_projectors(sys::System)
    D = prod(sys.dims)
    ops, labels = SparseMatrixCSC{ComplexF64,Int}[], String[]
    for lv in Iterators.product((0:n-1 for n in sys.dims)...)
        i = bare_index(sys, Dict(zip(sys.elements, lv)))
        push!(ops, sparse([i], [i], ComplexF64[1], D, D))
        push!(labels, join(lv))
    end
    order = sortperm(labels)
    return ops[order], labels[order]
end

"""
    Evolution

`times`; `expect[k, i]`, observable `k` at `times[i]`; `states`, the density
matrices or kets at `save_at`.
"""
struct Evolution
    times::Vector{Float64}
    expect::Matrix{Float64}
    states::Vector{Matrix{ComplexF64}}
end

"""
    evolve(model, levels, times; observables, save_at = [], dressed = false) -> Evolution

Start from the product state `levels` (e.g. `Dict(:q1 => 1)`; others in 0), or
with `dressed = true` from the eigenstate of the Hamiltonian at the operating
point that carries that name. Solves the master equation when the model has
collapse operators, the Schrodinger equation otherwise.
"""
function evolve(m::TimeModel, levels::AbstractDict, times::AbstractVector;
                observables::AbstractVector, save_at::AbstractVector = Float64[],
                dressed::Bool = false, reltol::Real = 1e-8, abstol::Real = 1e-8)
    psi = zeros(ComplexF64, prod(m.sys.dims))
    if dressed
        sp = diagonalize(m.sys)
        psi .= sp.V[:, dressed_index(sp, levels)[1]]
    else
        psi[bare_index(m.sys, levels)] = 1
    end
    at = collect(Float64, save_at)
    all(t -> first(times) <= t <= last(times), at) ||
        throw(ArgumentError("save_at lies outside the evolution"))
    kw = (; e_ops = [Qobj(O) for O in observables], progress_bar = Val(false), tstops = m.stops,
            reltol, abstol, maxiters = 10^8, saveat = isempty(at) ? [last(times)] : at)
    sol = isempty(m.sys.c_ops) ? sesolve(m.H, Qobj(psi), times; kw...) :
          mesolve(m.H, Qobj(psi), times, [Qobj(_sp(c)) for c in m.sys.c_ops]; kw...)
    ts = collect(sol.times_states)
    states = [Matrix{ComplexF64}(reshape(Array(sol.states[argmin(abs.(ts .- t))].data), length(psi), :)) for t in at]
    return Evolution(collect(Float64, times), real.(Array(sol.expect)), states)
end

end # module Dynamics
