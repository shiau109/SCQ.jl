"""
    Inference

From records to parameters: weighted least squares over the forward model
`Observables.predict`, with the design beliefs as priors. There are no inverse
formulas. See docs/design/digital_twin.md, sec. 8.

    cal = calibrate(tw; free = ["q1.Ec", "q1.Ej_max"], spec, nuisance = Dict("q1.ng" => Profile(5)))
    cal                    # the report; nothing has been written yet
    commit!(tw, cal)       # write it as the next version

It minimizes

    sum_records ((predict - value) / sigma)^2 + sum_priors ((x - mean) / sigma)^2.

Rules:

- The prior of a free parameter is its belief in `design.toml`, not in the
  current version: that version was already fitted to the records, and using
  it as a prior would count them twice. Parameters that are not free are held
  at their value in the current version.
- `Gaussian` gives a prior term. `Interval` gives hard bounds and no prior
  term. `Fixed` or unknown, once freed, has no prior at all.
- A `:cooldown` parameter has one value per cooldown of the records; a `:chip`
  parameter is shared by all of them.
- The covariance is the Laplace approximation at the optimum, except along a
  SQUID asymmetry near 0 (see `_covariance`). It trusts the records' sigmas and
  the model: when `chi2_red` is well above 1, the quoted uncertainties are too
  small.
"""
module Inference

using LinearAlgebra
using Random: MersenneTwister
using TOML
using SpecialFunctions: erfinv
using ..Params
using ..Devices
using ..Controls
using ..Records
using ..Twins
using ..Models
using ..Observables

import ..Twins: commit!

export transmon_from, Profile, Marginalize, Calibration, Estimate, calibrate, estimate, run_plan, read_plan,
       sample_devices, version_stages, stage_device, usual_spec, linear_spread, compare_records,
       shifted_records

# ---------------------------------------------------------------------------
# Nuisance parameters
# ---------------------------------------------------------------------------

abstract type NuisanceRule end

"""
    Profile(n)

Fit at each of `n` values spanning the interval (ends included). The estimate
is the mean over the values, each weighted by its likelihood exp(-chi2 / 2),
and the covariance is the mean covariance plus the scatter of the estimates.
Values the records rule out thus drop out, and values they cannot tell apart
count equally. For a parameter that is constant but unknown.
"""
struct Profile <: NuisanceRule
    n::Int
    Profile(n::Integer) = n >= 2 ? new(n) : throw(ArgumentError("Profile needs at least 2 points, got $n"))
end

"""
    Marginalize(n)

Average every prediction over `n` midpoints of the interval, then fit once. For
a parameter that moves during a measurement.
"""
struct Marginalize <: NuisanceRule
    n::Int
    Marginalize(n::Integer) = n >= 1 ? new(n) : throw(ArgumentError("Marginalize needs at least 1 point, got $n"))
end

_nodes(r::Profile, b::Interval) = collect(range(b.lo, b.hi; length = r.n))
_nodes(r::Marginalize, b::Interval) = [b.lo + (b.hi - b.lo) * (i - 0.5) / r.n for i in 1:r.n]

# ---------------------------------------------------------------------------
# Parameter keys ("q1.Ec", "q1_z.M.q1")
# ---------------------------------------------------------------------------

const Key = Tuple{Vararg{Symbol}}

_key(k::AbstractString) = Tuple(Symbol.(split(k, ".")))
_key(k::Tuple) = Symbol.(k)
_name(k::Key) = join(k, ".")

"""The schema entry of a parameter key; throws if the device cannot have it."""
function _spec(d::Device, k::Key)
    if length(k) == 3 && k[2] == :M && get(d.controls, k[1], nothing) isa FluxLine
        haskey(ELEMENT_SCHEMA[element(d, k[3]).type], :flux_offset) ||
            throw(ArgumentError("$(_name(k)): $(k[3]) is not flux-tunable"))
        return CONTROL_TYPES["flux_line"]
    elseif length(k) == 2
        k[2] == :rabi_per_amp && get(d.controls, k[1], nothing) isa DriveLine &&
            return CONTROL_TYPES["drive_line"]
        c = get(d.elements, k[1], get(d.couplings, k[1], nothing))
        if c !== nothing
            schema = c isa Element ? ELEMENT_SCHEMA[c.type] : COUPLING_SCHEMA[c.type]
            haskey(schema, k[2]) && return schema[k[2]]
        end
    end
    throw(ArgumentError("no parameter $(_name(k)) in the device; write \"q1.Ec\", " *
                        "\"<coupling>.g\" or \"<flux line>.M.<element>\""))
end

"""The `Param` of a key, or `nothing` when it is unknown."""
function _getparam(d::Device, k::Key)
    length(k) == 3 && return get(d.controls[k[1]].M, k[3], nothing)
    k[2] == :rabi_per_amp && return d.controls[k[1]].rabi_per_amp
    return hasparam(d, k[1], k[2]) ? param(d, k[1], k[2]) : nothing
end

const _POSITIVE = (:Ec, :Ej, :Ej_max, :f, :T1, :Tphi)

function _bounds(k::Key, belief)
    n = k[end]
    lo, hi = n in _POSITIVE && length(k) == 2 ? (1e-9, Inf) :
             n in (:kappa_int, :kappa_ext)    ? (0.0, Inf) :
             n == :d                          ? (0.0, 1.0) : (-Inf, Inf)
    belief isa Interval && return max(lo, belief.lo), min(hi, belief.hi)
    return lo, hi
end

# ---------------------------------------------------------------------------
# The problem
# ---------------------------------------------------------------------------

"""One fitted number: a parameter, or a parameter in one cooldown."""
struct Slot
    key::Key
    cooldown::Union{String,Nothing}   # nothing for a chip-scope parameter
    kind::Symbol
    scope::Symbol
    x0::Float64
    mean::Float64                     # prior; sigma = Inf when there is none
    sigma::Float64
    lo::Float64
    hi::Float64
    scale::Float64                    # the prior width, or the natural size without a prior
end

_slotname(s::Slot) = _name(s.key) * (s.cooldown === nothing ? "" : "@" * s.cooldown)
_hasprior(s::Slot) = isfinite(s.sigma)

struct Problem
    base::Device
    slots::Vector{Slot}
    records::Vector{Record}
    groups::Vector{Vector{Int}}       # record indices sharing a spectrum
    spec::ModelSpec
    averaged::Vector{Dict{Key,Float64}}  # Marginalize nodes (one empty Dict without any)
end

function _slots(base, prior, k::Key, cooldowns, start)
    sch = _spec(base, k)
    pb, pp = _getparam(base, k), _getparam(prior, k)
    scope = pp !== nothing ? pp.scope : pb !== nothing ? pb.scope : sch.scope
    belief = pp === nothing ? nothing : pp.belief
    lo, hi = _bounds(k, belief)

    x0 = haskey(start, k) ? Float64(start[k]) :
         pb !== nothing && hasnominal(pb) ? nominal(pb) :
         pp !== nothing && hasnominal(pp) ? nominal(pp) :
         belief isa Interval ? (belief.lo + belief.hi) / 2 :
         throw(ArgumentError("$(_name(k)) is unknown in the twin; give a starting value with " *
                             "`start = Dict(\"$(_name(k))\" => ...)`"))
    x0 = clamp(x0, lo, hi)
    mean, sigma = belief isa Gaussian && belief.sigma > 0 ? (belief.mean, belief.sigma) : (NaN, Inf)
    scale = isfinite(sigma) ? sigma :
            belief isa Interval && belief.hi > belief.lo ? spread(belief) :
            sch.kind == :flux ? 0.5 :
            sch.kind == :none || x0 == 0 ? (sch.kind == :freq ? 0.01 : 1.0) : abs(x0)
    cds = scope == :cooldown ? cooldowns : [nothing]
    return [Slot(k, c, sch.kind, scope, x0, mean, sigma, lo, hi, scale) for c in cds]
end

_updates(p::Problem, x, cooldown) = Dict{Any,Param}(
    s.key => Param(Fixed(xi), s.kind; scope = s.scope)
    for (s, xi) in zip(p.slots, x) if s.cooldown === nothing || s.cooldown == cooldown)

_fixed(d::Device, vals) = with_params(d, Dict{Any,Param}(
    k => Param(Fixed(v), _spec(d, k).kind; scope = _spec(d, k).scope) for (k, v) in vals))

"""The predictions of all records at `x`."""
function _predictions(p::Problem, x)
    out = zeros(length(p.records))
    for g in p.groups
        r1 = p.records[g[1]]
        dev = with_params(p.base, _updates(p, x, r1.cooldown))
        for node in p.averaged
            sp = diagonalize(assemble(isempty(node) ? dev : _fixed(dev, node), r1.at, p.spec))
            for i in g
                r = p.records[i]
                out[i] += predict(sp, r.observable, r.target) / length(p.averaged)
            end
        end
    end
    return out
end

"""
Weighted residuals (records, then priors); `nothing` where the model has no answer: a dressed state
without a name, or a transmon without a Josephson energy.
"""
function _residuals(p::Problem, x)
    pred = try
        _predictions(p, x)
    catch err
        err isa Union{AmbiguousLabel,NotATransmon} || rethrow()
        return nothing
    end
    data = [(q - r.value) / r.sigma for (q, r) in zip(pred, p.records)]
    return vcat(data, [(xi - s.mean) / s.sigma for (xi, s) in zip(x, p.slots) if _hasprior(s)])
end

"""
Jacobian of `R(x)` with respect to `x / scale`, by central differences; `r0 = R(x)`.
`R` returns `nothing` where the model has no answer.
"""
function _jacobian(R::Function, x, r0, lo, hi, scale)
    J = zeros(length(r0), length(x))
    for j in eachindex(x)
        # 1e-4 balances truncation (~1e-8) against the rounding of the eigenvalues, which at
        # 1e-5 was already as large as the information in the weakest direction of kHz records
        h = 1e-4 * max(abs(x[j]), 0.1)
        xp, xm = copy(x), copy(x)
        xp[j] = min(x[j] + h, hi[j])
        xm[j] = max(x[j] - h, lo[j])
        rp, rm = R(xp), R(xm)
        rp === nothing && (rp = r0; xp = x)      # one-sided next to a point without an answer
        rm === nothing && (rm = r0; xm = x)
        xp[j] > xm[j] || continue
        J[:, j] = (rp .- rm) ./ (xp[j] - xm[j]) .* scale[j]
    end
    return J
end

_jacobian(p::Problem, x, r0) = _jacobian(y -> _residuals(p, y), x, r0,
    getfield.(p.slots, :lo), getfield.(p.slots, :hi), getfield.(p.slots, :scale))

# ---------------------------------------------------------------------------
# Levenberg-Marquardt with bounds
# ---------------------------------------------------------------------------

struct Solution
    x::Vector{Float64}
    cost::Float64
    J::Matrix{Float64}        # scaled columns
    converged::Bool
end

# The model depends on the SQUID asymmetry only through d^2, so its derivative with
# respect to d vanishes at d = 0, and a least-squares step in d is meaningless there.
# The fitter works in u = d^2; everything outside `_minimize` sees d.
_squared(s::Slot) = length(s.key) == 2 && s.key[2] == :d
_inner(s::Slot, x) = _squared(s) ? x^2 : x
_outer(s::Slot, u) = _squared(s) ? sqrt(max(u, 0.0)) : u

"""
Second-order correction to the step `v` (geodesic acceleration, Transtrum and
Sethna 2012). When two parameters nearly compensate each other (Ec and Ej_max
against f01 known to kHz), chi2 is a narrow bent valley; a straight step leaves
it at once, and the fit creeps. The correction follows the bend. Zero when it
is not small against the step, i.e. where the expansion cannot be trusted.
`J` and `v` cover the active parameters; only the `free` ones are corrected.
"""
function _bend(R, r, J, v, M, free)
    none = zeros(count(free))
    h = 0.1
    rh = R(h * v)
    rh === nothing && return none
    rvv = 2 / h * ((rh - r) / h - J * v)
    a = -(M[free, free] \ (J[:, free]' * rvv)) / 2
    return all(isfinite, a) && 2 * norm(a) <= 0.75 * norm(v) ? a : none
end

"""
The minimum of the damped quadratic model within the bounds `lb <= v <= ub`: a
component that would cross its bound is put on it and the others are solved
again. Cutting the full step off instead leaves the others where they only
make sense together with the part that was cut.
"""
function _bounded_step(M, g, lb, ub)
    v, free = zeros(length(g)), trues(length(g))
    while any(free)
        v[free] = -(M[free, free] \ (g[free] + M[free, .!free] * v[.!free]))
        out = free .& ((v .< lb) .| (v .> ub))
        any(out) || break
        v[out] = clamp.(v[out], lb[out], ub[out])
        free .&= .!out
    end
    return v, free
end

function _minimize(p::Problem, x0; maxiter = 200)
    lo, hi = _inner.(p.slots, getfield.(p.slots, :lo)), _inner.(p.slots, getfield.(p.slots, :hi))
    scale = getfield.(p.slots, :scale)
    outer(u) = _outer.(p.slots, u)
    R(u) = _residuals(p, outer(u))
    done(u, r, cost, ok) = (x = outer(u); Solution(x, cost, _jacobian(p, x, r), ok))

    u = _inner.(p.slots, x0)
    r = R(u)
    r === nothing && return nothing
    cost, damp = sum(abs2, r), 1e-3
    for _ in 1:maxiter
        J = _jacobian(R, u, r, lo, hi, scale)
        g = J' * r
        # a parameter at a bound that the fit pushes outward stays there
        act = .!((u .<= lo .&& g .> 0) .|| (u .>= hi .&& g .< 0))
        any(act) || return done(u, r, cost, true)
        Ja, ga = J[:, act], g[act]
        A = Ja' * Ja
        D = Diagonal(diag(A) .+ 1e-9 * maximum(diag(A)) .+ 1e-30)
        # The drop in chi2 a full step could still bring. Below 1e-8 the point is the optimum
        # (relative to chi2 when that is large: a bad fit's residuals amplify the rounding in J).
        gain = dot(ga, (A + 1e-9 * D) \ ga)
        gain < 1e-8 * max(1, cost) && return done(u, r, cost, true)
        lb, ub = (lo[act] .- u[act]) ./ scale[act], (hi[act] .- u[act]) ./ scale[act]
        move(v) = (w = copy(u); w[act] .+= scale[act] .* v; clamp.(w, lo, hi))
        while true
            M = A + damp * D
            v, free = _bounded_step(M, ga, lb, ub)
            any(free) && (v[free] .+= _bend(w -> R(move(w)), r, Ja, v, M, free))
            ut = move(v)
            rt = R(ut)
            if rt !== nothing && sum(abs2, rt) < cost
                u, r, cost = ut, rt, sum(abs2, rt)
                damp = max(damp / 10, 1e-12)
                break
            end
            damp *= 5
            # no downhill step left: accept only if what remains is statistically nothing
            damp > 1e12 && return done(u, r, cost, gain < max(1e-3, 1e-6 * cost))
        end
    end
    return done(u, r, cost, false)
end

"""
Starting points: `x0`, then `n - 1` points spread over the priors. They come from
a fixed low-discrepancy sequence, so a calibration is reproducible.
"""
function _starts(p::Problem, x0, n)
    m = length(p.slots)
    phi = 2.0
    for _ in 1:60
        phi = (1 + phi)^(1 / (m + 1))
    end
    out = [copy(x0)]
    for i in 1:n-1
        x = map(enumerate(p.slots)) do (j, s)
            u = clamp(mod(0.5 + i * phi^(-j), 1), 1e-3, 1 - 1e-3)
            z = sqrt(2) * erfinv(2u - 1)
            v = _hasprior(s) ? s.mean + s.sigma * z :
                isfinite(s.lo) && isfinite(s.hi) ? s.lo + (s.hi - s.lo) * u :
                s.kind == :flux ? s.x0 + (u - 0.5) : s.x0 + 0.1 * s.scale * z
            clamp(v, s.lo, s.hi)
        end
        push!(out, x)
    end
    return out
end

"""
The order in frequency of the elements' own f01, at every operating point of the
records. Two starting points with different orders are separated by a crossing,
where dressed states lose their names: the fit cannot walk from one to the other.
"""
function _order(p::Problem, x)
    out = Vector{Int}[]
    els = modelled(p.spec)
    for g in p.groups
        r = p.records[g[1]]
        dev = with_params(p.base, _updates(p, x, r.cooldown))
        isempty(p.averaged[1]) || (dev = _fixed(dev, p.averaged[1]))
        pp = resolve(dev, r.at)
        f = [(E = local_model(dev, e, pp, p.spec.reps[e]).E; length(E) > 1 ? E[2] : 0.0) for e in els]
        push!(out, sortperm(f))
    end
    return unique(out)
end

"""How many orders of the elements get starting points of their own."""
const _MAX_ORDERS = 4

"""
The starting points to fit from: the first `n` usable ones of each order of the
elements (`_order`), for the `_MAX_ORDERS` orders the priors make most likely,
and `x0`. A single element has one order, hence `n` points. A point where the
model has no answer is replaced by the next one of the sequence.
"""
function _usable_starts(p::Problem, x0, n)
    n == 1 && return [copy(x0)]
    single = length(modelled(p.spec)) == 1
    orders = Vector{Vector{Int}}[]
    found = Dict{Vector{Vector{Int}},Vector{Vector{Float64}}}()
    for x in _starts(p, x0, 20n)
        _residuals(p, x) === nothing && continue
        o = single ? Vector{Int}[] : _order(p, x)
        haskey(found, o) || push!(orders, o)
        push!(get!(found, o, Vector{Float64}[]), x)
        single && length(found[o]) == n && break
    end
    isempty(orders) && return [copy(x0)]
    sort!(orders; by = o -> -length(found[o]))              # stable: ties stay in order of appearance
    out = reduce(vcat, [first(found[o], n) for o in first(orders, _MAX_ORDERS)])
    return x0 in out || _residuals(p, x0) === nothing ? out : [[copy(x0)]; out]
end

"""Information of the posterior in scaled parameters below which a direction counts as undetermined
(its uncertainty would exceed 100 times the parameter's natural size)."""
const _MIN_INFO = 1e-4

"""
Laplace covariance (physical units) for the Jacobian `J` in scaled parameters: with infinite
variance for undetermined parameters, and without those directions.
"""
function _laplace(J, scale)
    F = eigen(Symmetric(J' * J))
    ok = F.values .>= _MIN_INFO
    V = F.vectors[:, ok]
    C0 = scale .* (V * Diagonal(1 ./ F.values[ok]) * V') .* scale'
    C0 = (C0 + C0') / 2
    C = copy(C0)
    for k in findall(.!ok), j in eachindex(scale)
        abs(F.vectors[j, k]) > 1e-3 && (C[j, j] = Inf)
    end
    return C, C0
end

"""
Posterior covariance (physical units); infinite variance for undetermined parameters.

The Laplace approximation fails for the SQUID asymmetry d near 0. The model
depends on d^2, so its slope in d vanishes there and d looks independent of
everything else, while in truth a larger d moves the parameters that make up for
it (the flux-line coefficient M above all). For a d within 10 sigma of 0 the
other parameters therefore follow d^2 along the valley, and the posterior of d
is integrated numerically. The variances are about the estimate, not the mean.
"""
function _covariance(p::Problem, sol::Solution)
    scale = [s.scale for s in p.slots]
    C, _ = _laplace(sol.J, scale)
    near = [j for j in eachindex(p.slots) if _squared(p.slots[j]) && sol.x[j] < 10 * sqrt(C[j, j])]
    isempty(near) && return C
    rest = setdiff(eachindex(p.slots), near)
    n = length(p.records)
    r = _residuals(p, sol.x)
    out = zeros(size(C))
    Jr = sol.J[:, rest] ./ scale[rest]'
    out[rest, rest], C0 = isempty(rest) ? (zeros(0, 0), zeros(0, 0)) : _laplace(sol.J[:, rest], scale[rest])
    for j in near
        s, d = p.slots[j], sol.x[j]
        shifted(u) = (x = copy(sol.x); x[j] = sqrt(u); _residuals(p, x))
        h = 1e-4 * max(d^2, 0.1)
        up, down = shifted(d^2 + h), d^2 > h ? shifted(d^2 - h) : nothing
        slope = zeros(length(r))                            # of the record residuals, in d^2
        if up !== nothing
            slope[1:n] = down === nothing ? (up - r)[1:n] ./ h : (up - down)[1:n] ./ 2h
        elseif down !== nothing
            slope[1:n] = (r - down)[1:n] ./ h
        end
        follow = -C0 * (Jr' * slope)                        # d(others) / d(d^2) along the valley
        along = slope + Jr * follow
        b, c = 2dot(r, along), dot(along, along)
        cost(y) = (du = y^2 - d^2; b * du + c * du^2 + (_hasprior(s) ? ((y - s.mean) / s.sigma)^2 : 0.0))
        dd, du, uu = _moments(cost, s.lo, s.hi, d)
        out[rest, rest] += uu * follow * follow'
        out[rest, j] = out[j, rest] = du * follow
        out[j, j] = isfinite(C[j, j]) ? dd : Inf
    end
    return out
end

"""
The second moments of `y - x`, of `(y - x)(y^2 - x^2)` and of `y^2 - x^2`, for y in [lo, hi] with
density `exp(-cost(y) / 2)`. The grid is refined around the part that counts.
"""
function _moments(cost, lo, hi, x)
    a, b = lo, hi
    y, w = Float64[], Float64[]
    for _ in 1:10
        y = sort!(unique!([collect(range(a, b; length = 801)); clamp(x, a, b)]))
        c = cost.(y)
        w = exp.(-(c .- minimum(c)) ./ 2)
        in_ = findall(>(1e-10), w)
        a1, b1 = y[max(in_[1] - 1, 1)], y[min(in_[end] + 1, length(y))]
        b1 - a1 > 0.5 * (b - a) && break
        a, b = a1, b1
    end
    step = [(y[min(i + 1, end)] - y[max(i - 1, 1)]) / 2 for i in eachindex(y)]
    w .*= step
    w ./= sum(w)
    e, u = y .- x, y .^ 2 .- x^2
    return sum(w .* e .^ 2), sum(w .* e .* u), sum(w .* u .^ 2)
end

struct Fit
    best::Solution
    cov::Matrix{Float64}
    agreeing::Int                     # starts that ended at the best solution
    alternatives::Vector{Tuple{Vector{Float64},Float64}}   # other solutions within delta chi2 < 9
end

"""
Fit from every start. With more than `n` of them, in rounds of a few iterations
after each of which the worse half is dropped: a start on the wrong side of a
crossing creeps for hundreds of iterations and never gets there.
"""
function _solutions(p::Problem, starts, n; round = 12)
    run(xs, maxiter) = begin
        out = Vector{Union{Solution,Nothing}}(undef, length(xs))
        Threads.@threads :dynamic for i in eachindex(xs)
            out[i] = _minimize(p, xs[i]; maxiter)
        end
        Solution[s for s in out if s !== nothing]
    end
    length(starts) <= n && return run(starts, 200)
    done, alive = Solution[], starts
    while !isempty(alive)
        sols = run(alive, length(alive) == 1 ? 200 : round)
        append!(done, filter(s -> s.converged, sols))
        length(alive) == 1 && return append!(done, filter(s -> !s.converged, sols))
        left = sort!(filter(s -> !s.converged, sols); by = s -> s.cost)
        alive = [s.x for s in first(left, div(length(alive), 2))]
    end
    return done
end

function _fit(p::Problem, starts, n = length(starts))
    # outside the threads: throws what is wrong with the question, or why there is no answer
    r = _residuals(p, starts[1])
    r === nothing && all(x -> _residuals(p, x) === nothing, starts) && _predictions(p, starts[1])
    sols = _solutions(p, starts, n)
    isempty(sols) && error("no starting point could be evaluated")
    conv = filter(s -> s.converged, sols)
    isempty(conv) && error("the calibration did not converge from any of $(length(starts)) starting points")
    sort!(conv; by = s -> s.cost)
    best = conv[1]
    cov = _covariance(p, best)
    sig = [isfinite(v) ? sqrt(v) : Inf for v in diag(cov)]
    same(a, b) = all(abs(a[j] - b[j]) <= 0.1 * sig[j] + 1e-6 * p.slots[j].scale for j in eachindex(a))
    alt = Tuple{Vector{Float64},Float64}[]
    agreeing = 0
    for s in conv
        if same(s.x, best.x)
            agreeing += 1
        elseif s.cost - best.cost < 9 && !any(same(s.x, a[1]) for a in alt)
            push!(alt, (s.x, s.cost - best.cost))
        end
    end
    return Fit(best, cov, agreeing, alt)
end

# ---------------------------------------------------------------------------
# The result
# ---------------------------------------------------------------------------

"""One calibrated parameter. `cooldown` is `nothing` for a chip-scope parameter."""
struct Estimate
    name::String
    key::Key
    cooldown::Union{String,Nothing}
    value::Float64
    sigma::Float64
    prior::Union{Belief,Nothing}
    at_bound::Bool
end

"""
    Calibration

The result of `calibrate`; printing it gives the report.

- `device`: the base device with the estimates put in (as `Gaussian`), except the
  `locals`: those belong to this fit's model only, and keep the base's value;
- `estimates`, `covariance`: the fitted numbers, in the same order;
- `residuals`: per record `(record, predicted, pull)`, pull = (predicted - value) / sigma;
- `chi2_data`, `chi2_prior`, `dof`, `chi2_red`: `dof` counts the prior terms as data;
- `directions`: the identifiability report, strongest first. Each is
  `(strength, components)`: the singular value of the records' Jacobian with
  every parameter measured in units of its prior width (or its natural size
  without a prior). Below 1 the records say less than the prior about it;
- `undetermined`: the parameters nothing constrains, with infinite sigma;
- `profile`: per `Profile` point `(nuisance, values, chi2_data, weight)`;
- `alternatives`: other solutions within a chi2 of 9 of the best;
- `notes`: what the numbers do not include.
"""
struct Calibration
    device::Device
    estimates::Vector{Estimate}
    covariance::Matrix{Float64}
    residuals::Vector{@NamedTuple{record::Record, predicted::Float64, pull::Float64}}
    chi2_data::Float64
    chi2_prior::Float64
    dof::Int
    chi2_red::Float64
    directions::Vector{@NamedTuple{strength::Float64, components::Vector{Pair{String,Float64}}}}
    undetermined::Vector{String}
    profile::Vector{@NamedTuple{nuisance::Dict{String,Float64}, values::Vector{Float64}, chi2_data::Float64, weight::Float64}}
    alternatives::Vector{@NamedTuple{values::Vector{Float64}, dchi2::Float64}}
    nstart::Int
    agreeing::Int
    spec::ModelSpec
    nuisance::Dict{String,NuisanceRule}
    base::String
    prior::String
    design_hash::String
    notes::Vector{String}
    locals::Vector{String}
end

"""The `Estimate` called `name` (`"q1.Ec"`, or `"q1.flux_offset@CD3"` with several cooldowns)."""
function estimate(cal::Calibration, name::AbstractString)
    hit = [e for e in cal.estimates if e.name == name]
    isempty(hit) && (hit = [e for e in cal.estimates if _name(e.key) == name])
    length(hit) == 1 || throw(ArgumentError("$name names $(length(hit)) estimates; have: " *
                                            join((e.name for e in cal.estimates), ", ")))
    return hit[1]
end

# ---------------------------------------------------------------------------
# calibrate
# ---------------------------------------------------------------------------

"""
    calibrate(base::Device, prior::Device, records; free, spec, ...) -> Calibration
    calibrate(tw::Twin; free, spec, records = records(tw), base = :head, prior = "design", ...)

Fit the `free` parameters to `records`. Nothing is written; see `commit!`.

- `free`: parameter names, e.g. `["q1.Ec", "q1_z.M.q1"]`;
- `spec`: the `ModelSpec` used for every record;
- `nuisance`: `Dict("q1.ng" => Profile(5))` or `Marginalize(8)`, for parameters
  whose belief is an interval;
- `start`: starting values, needed for a parameter the twin does not know;
- `locals`: free parameters that serve this fit only. The model leaves out what
  dresses an element (the resonator of a qubit, say), so its Ej_max takes that
  shift up: right in this model, wrong in the device. `anchor` does the same when
  the model is used;
- `cooldown`: which cooldown's values go into the device, needed when the
  records span several and a `:cooldown` parameter is free;
- `nstart`: how many starting points to try (default 8). f01 is periodic in
  flux, so one start can end in a wrong minimum. With several elements it is the
  number for each order of their frequencies (coupler above or below the qubit,
  say; at most 4 orders), because a fit cannot cross from one to another. They
  run on Julia's threads. `nstart = 1` starts from the given values only.

`prior` may be a version instead of the design only if none of the records
went into that version or its ancestors.
"""
function calibrate(base::Device, prior::Device, recs::AbstractVector{Record};
                   free, spec::ModelSpec, nuisance = Dict(), start = Dict(), locals = String[],
                   cooldown::Union{AbstractString,Nothing} = nothing, nstart::Integer = 8,
                   base_id::AbstractString = "", prior_id::AbstractString = "",
                   design_hash::AbstractString = "")
    isempty(recs) && throw(ArgumentError("no records to calibrate on"))
    nstart >= 1 || throw(ArgumentError("nstart must be at least 1, got $nstart"))
    keys_ = Key[_key(k) for k in free]
    isempty(keys_) && throw(ArgumentError("no free parameters"))
    allunique(keys_) || throw(ArgumentError("a free parameter is listed twice"))
    nuis = Dict{Key,NuisanceRule}(_key(k) => r for (k, r) in nuisance)
    starts = Dict{Key,Float64}(_key(k) => v for (k, v) in start)
    stray = setdiff(keys(starts), keys_)
    isempty(stray) || throw(ArgumentError("`start` names $(join(_name.(stray), ", ")), not a free parameter"))

    own = Key[_key(k) for k in locals]
    for k in own
        k in keys_ || throw(ArgumentError("`locals` names $(_name(k)), not a free parameter"))
        _getparam(base, k) === nothing && throw(ArgumentError(
            "$(_name(k)) cannot be local: the device has no value for it to keep"))
    end
    length(own) < length(keys_) || throw(ArgumentError("every free parameter is local: nothing would be calibrated"))

    beliefs = Dict{Key,Interval}()
    for k in keys(nuis)
        k in keys_ && throw(ArgumentError("$(_name(k)) is both free and a nuisance parameter"))
        _spec(base, k)
        q = _getparam(base, k)
        (q !== nothing && q.belief isa Interval) || throw(ArgumentError(
            "nuisance parameter $(_name(k)) must have an interval belief (range = [lo, hi])"))
        beliefs[k] = q.belief
    end

    cooldowns = sort!(unique(r.cooldown for r in recs))
    slots = reduce(vcat, [_slots(base, prior, k, cooldowns, starts) for k in keys_])
    if any(s -> s.cooldown !== nothing, slots)
        if cooldown === nothing
            length(cooldowns) == 1 || throw(ArgumentError(
                "the records span cooldowns $(join(cooldowns, ", ")); say which one the device should " *
                "describe with `cooldown`"))
            cooldown = cooldowns[1]
        end
        cooldown in cooldowns || throw(ArgumentError("no record is from cooldown $cooldown"))
    end

    groups = Dict{Any,Vector{Int}}()
    for (i, r) in enumerate(recs)
        push!(get!(groups, (r.cooldown, sort!([string(k) => string(v isa AbstractDict ? sort!(collect(v)) : v)
                                               for (k, v) in r.at.settings])), Int[]), i)
    end
    grid(T) = _grid([(k, _nodes(r, beliefs[k])) for (k, r) in sort!(collect(nuis); by = first) if r isa T])
    problem(b) = Problem(b, slots, collect(recs), sort!(collect(values(groups))), spec, grid(Marginalize))

    # one fit per Profile point (a single one without any), each started from the last
    nodes = grid(Profile)
    fits, preds, tried = Fit[], Vector{Float64}[], 0
    for (i, node) in enumerate(nodes)
        p = problem(isempty(node) ? base : _fixed(base, node))
        x0 = i == 1 ? [s.x0 for s in slots] : fits[end].best.x
        starts = i == 1 ? _usable_starts(p, x0, nstart) : [x0]
        i == 1 && (tried = length(starts))
        push!(fits, _fit(p, starts, i == 1 ? nstart : 1))
        push!(preds, _predictions(p, fits[end].best.x))
    end

    nf, m = length(fits), length(slots)
    xs = [f.best.x for f in fits]
    costs = [f.best.cost for f in fits]
    w = exp.(-(costs .- minimum(costs)) ./ 2)
    w ./= sum(w)
    x = sum(w .* xs)
    cov = sum(wi .* f.cov for (wi, f) in zip(w, fits) if wi > 0) .+
          sum(wi .* (xi .- x) * (xi .- x)' for (wi, xi) in zip(w, xs))
    sigma = [isfinite(cov[j, j]) ? sqrt(cov[j, j]) : Inf for j in 1:m]
    chi2s = [sum(abs2, (q .- [r.value for r in recs]) ./ [r.sigma for r in recs]) for q in preds]
    chi2_data = dot(w, chi2s)
    chi2_prior = dot(w, costs) - chi2_data
    pred = sum(w .* preds)
    dof = length(recs) + count(_hasprior, slots) - m

    names = length(cooldowns) == 1 ? [_name(s.key) for s in slots] : _slotname.(slots)
    est = [Estimate(names[j], s.key, s.cooldown, x[j], sigma[j],
                    (q = _getparam(prior, s.key); q === nothing ? nothing : q.belief),
                    any(i -> w[i] > 1e-3 && !(s.lo < xs[i][j] < s.hi), 1:nf)) for (j, s) in enumerate(slots)]

    # identifiability from the records alone, at the best Profile point
    F = svd(fits[argmax(w)].best.J[1:length(recs), :]; full = true)
    strength(i) = i <= length(F.S) ? F.S[i] : 0.0
    directions = [(strength = strength(i),
                   components = [names[j] => F.V[j, i] for j in sortperm(abs.(F.V[:, i]); rev = true)
                                 if abs(F.V[j, i]) > 0.1]) for i in 1:m]

    dev = with_params(base, Dict{Any,Param}(
        e.key => Param(isfinite(e.sigma) ? Gaussian(e.value, e.sigma) : Fixed(e.value),
                       s.kind; source = "calib", scope = s.scope)
        for (e, s) in zip(est, slots) if (e.cooldown === nothing || e.cooldown == cooldown) && !(e.key in own)))

    return Calibration(dev, est, cov,
        [(record = r, predicted = q, pull = (q - r.value) / r.sigma) for (r, q) in zip(recs, pred)],
        chi2_data, chi2_prior, dof, dof > 0 ? (chi2_data + chi2_prior) / dof : NaN,
        directions, [e.name for e in est if !isfinite(e.sigma)],
        isempty(nodes[1]) ? [] : [(nuisance = Dict(_name(k) => v for (k, v) in node), values = f.best.x,
                                   chi2_data = c, weight = wi) for (node, f, c, wi) in zip(nodes, fits, chi2s, w)],
        [(values = a, dchi2 = dc) for (a, dc) in fits[1].alternatives],
        tried, fits[1].agreeing, spec, Dict(_name(k) => r for (k, r) in nuis),
        String(base_id), String(prior_id), String(design_hash),
        vcat(_notes(base, spec, keys_, nuis, cooldowns), nf > 1 && 1 / sum(abs2, w) < 1.5 ?
            ["the records single out one Profile point; use a finer grid, or free the nuisance parameter"] : String[]),
        _name.(own))
end

"""All combinations of nuisance values, as `Dict`s; `[Dict()]` when there are none."""
function _grid(axes)
    out = [Dict{Key,Float64}()]
    for (k, vals) in axes
        out = [merge(d, Dict{Key,Float64}(k => v)) for d in out for v in vals]
    end
    return out
end

"""Held parameters whose uncertainty, or change between cooldowns, the estimates leave out."""
function _notes(base, spec, free, nuis, cooldowns)
    uncertain, moving = String[], String[]
    candidates = Key[]
    for e in modelled(spec)
        append!(candidates, [(e, n) for n in (:Ec, :Ej, :Ej_max, :d, :flux_offset, :ng, :f) if hasparam(base, e, n)])
        append!(candidates, [(l, :M, e) for (l, _) in flux_lines_reaching(base, e)])
    end
    append!(candidates, [(c, :g) for c in coupling_names(base)
                         if all(in(modelled(spec)), base.couplings[c].between) && hasparam(base, c, :g)])
    for k in candidates
        (k in free || haskey(nuis, k)) && continue
        q = _getparam(base, k)
        q.belief isa Gaussian && q.belief.sigma > 0 && push!(uncertain, _name(k))
        q.scope == :cooldown && k[end] != :ng && push!(moving, _name(k))
    end
    out = String[]
    isempty(uncertain) || push!(out, "held at their nominal value, uncertainty not propagated: " * join(uncertain, ", "))
    length(cooldowns) > 1 && !isempty(moving) &&
        push!(out, "held at one value for all cooldowns: " * join(moving, ", "))
    return out
end

function calibrate(tw::Twin; records::AbstractVector{Record} = Twins.records(tw),
                   base = :head, prior::AbstractString = "design", kwargs...)
    base_id = base === :head ? head(tw) : String(base)
    prior == "design" || _refuse_reuse(tw, prior, records)
    design = device(tw; version = "design")
    return calibrate(device(tw; version = base_id), device(tw; version = prior), records;
                     base_id, prior_id = prior, design_hash = content_hash(design), kwargs...)
end

"""Throw if any record already went into version `id` or an ancestor."""
function _refuse_reuse(tw, id, recs)
    used = Set{String}()
    v = id
    while v != "design"
        info = version_info(tw, v)
        union!(used, info["records"])
        v = info["parent"]
    end
    for r in recs
        tag = haskey(r.source, "sha256") ? "$(r.source["file"])#$(r.source["sha256"])" : nothing
        tag === nothing && throw(ArgumentError(
            "prior = $id: a record without a source file cannot be checked against that version's records"))
        tag in used && throw(ArgumentError(
            "prior = $id was already calibrated on $(r.source["file"]); using it again would count it " *
            "twice. Use prior = \"design\" with all the records, or leave that file out"))
    end
end

# ---------------------------------------------------------------------------
# commit!
# ---------------------------------------------------------------------------

_rule_string(r::NuisanceRule) = "$(nameof(typeof(r)))($(r.n))"

"""
    commit!(tw, cal::Calibration; notes = "", set_head = true) -> id

Write a calibration as the next version, with its records, spec, chi2 and full
covariance. Refuses one with undetermined parameters, and one made from a
design that has changed since.
"""
function commit!(tw::Twin, cal::Calibration; notes::AbstractString = "", set_head::Bool = true,
                 parent::AbstractString = cal.base, method::AbstractString = "calibrate:wls")
    isempty(cal.undetermined) || throw(ArgumentError(
        "the records do not determine $(join(cal.undetermined, ", ")); give them a prior (sigma) in " *
        "the design, add records, or do not free them"))
    isempty(parent) && throw(ArgumentError("this calibration was not made from a twin, or is a later " *
        "stage of a plan; commit the whole result of `run_plan`"))
    cal.design_hash == content_hash(device(tw; version = "design")) || throw(ArgumentError(
        "design.toml has changed since this calibration; calibrate again"))
    return commit!(tw, _stamped(tw, cal.device, _kept(cal)); method, parent,
                   records = [r.record for r in cal.residuals], spec = spec_string(cal.spec),
                   summary = _summary(cal), notes, set_head)
end

"""
    commit!(tw, result_of_run_plan; notes = "", set_head = true, allow_shifted = false) -> id

Write a staged calibration as one version, with the records and the summary of every stage.
Refuses a plan whose later stages spoiled an earlier one (`shifted_records`), unless `allow_shifted`.
"""
function commit!(tw::Twin, stages::AbstractVector{<:Pair{<:AbstractString,Calibration}};
                 notes::AbstractString = "", set_head::Bool = true, allow_shifted::Bool = false)
    isempty(stages) && throw(ArgumentError("an empty plan"))
    cals = last.(stages)
    cals[1].design_hash == content_hash(device(tw; version = "design")) || throw(ArgumentError(
        "design.toml has changed since this calibration; calibrate again"))
    allow_shifted || _refuse_shifted(stages)
    ests = reduce(vcat, [_kept(c) for c in cals])
    return commit!(tw, _stamped(tw, cals[end].device, ests); method = "calibrate:wls:staged",
                   parent = cals[1].base, records = [r.record for c in cals for r in c.residuals],
                   spec = join(("[$n] $(spec_string(c.spec))" for (n, c) in stages), " | "),
                   summary = Dict("stages" => [merge(_summary(c), Dict("name" => n)) for (n, c) in stages]),
                   notes, set_head)
end

"""The estimates that describe the device: all but the `locals`."""
_kept(cal::Calibration) = [e for e in cal.estimates if !(_name(e.key) in cal.locals)]

"""`dev` with the source of every estimated parameter set to the coming version."""
function _stamped(tw, dev, ests)
    id = next_version(tw)
    return with_params(dev, Dict{Any,Param}(
        e.key => (q = _getparam(dev, e.key); Param(q.belief, q.kind; source = "calib:$id", scope = q.scope))
        for e in ests))
end

function _summary(cal::Calibration)
    summary = Dict{String,Any}(
        "n_records" => length(cal.residuals), "chi2_data" => cal.chi2_data,
        "chi2_prior" => cal.chi2_prior, "dof" => cal.dof, "prior" => cal.prior,
        "free" => [e.name for e in cal.estimates], "values" => [e.value for e in cal.estimates],
        "covariance" => [cal.covariance[i, :] for i in axes(cal.covariance, 1)])
    cal.dof > 0 && (summary["chi2_red"] = cal.chi2_red)
    isempty(cal.locals) || (summary["locals"] = cal.locals)
    summary["files"] = sort!(unique(String[r.record.source["file"] for r in cal.residuals if haskey(r.record.source, "file")]))
    isempty(cal.nuisance) || (summary["nuisance"] = Dict(k => _rule_string(r) for (k, r) in cal.nuisance))
    return summary
end

# ---------------------------------------------------------------------------
# Staged plans
# ---------------------------------------------------------------------------

const _STAGE_KEYS = ("name", "free", "records", "spec", "nuisance", "start", "cooldown", "nstart", "locals")

"""
    read_plan(path) -> Vector of stages

A staged calibration plan:

    [[stage]]
    name     = "q1 with its resonator"
    free     = ["q1.Ec", "q1.Ej_max", "r1.f", "q1_r1.g"]
    spec     = { q1 = "Charge(15,6)", r1 = "Fock(4)" }
    records  = { elements = ["q1", "r1"], observable = ["f01", "f_r", "chi"] }   # filters; omit for all
    nuisance = { "q1.ng" = "Profile(5)" }

`records` may filter by `observable`, by `cooldown`, and by either `target` (the
record's target is exactly these names) or `elements` (it uses no other names:
`["q1", "r1"]` takes the f01 of q1, the f_r of r1 and the chi of both). `file` takes
the record files whose names begin with one of the given strings (a run's time stamp).

`locals = ["q1.Ej_max"]` names free parameters that serve this stage only (see
`calibrate`): a pair with its coupler, modelled without the resonators.
"""
function read_plan(path::AbstractString)
    raw = TOML.parsefile(path)
    bad = setdiff(keys(raw), ("stage",))
    isempty(bad) || throw(ArgumentError("$path: unknown key(s) $(join(bad, ", "))"))
    stages = get(raw, "stage", [])
    isempty(stages) && throw(ArgumentError("$path: no [[stage]]"))
    return [_stage(s, "$(basename(path)) stage $i") for (i, s) in enumerate(stages)]
end

function _stage(s, where)
    bad = setdiff(keys(s), _STAGE_KEYS)
    isempty(bad) || throw(ArgumentError("$where: unknown key(s) $(join(sort!(collect(bad)), ", "))"))
    for k in ("free", "spec")
        haskey(s, k) || throw(ArgumentError("$where: missing `$k`"))
    end
    filt = get(s, "records", Dict())
    bad = setdiff(keys(filt), ("observable", "target", "elements", "cooldown", "file"))
    isempty(bad) || throw(ArgumentError("$where: unknown record filter(s) $(join(sort!(collect(bad)), ", "))"))
    haskey(filt, "target") && haskey(filt, "elements") &&
        throw(ArgumentError("$where: filter the records by `target` or by `elements`, not both"))
    return (name = String(get(s, "name", where)), free = String.(s["free"]), spec = parse_spec(s["spec"]),
            filter = filt, nuisance = Dict(k => _parse_rule(v) for (k, v) in get(s, "nuisance", Dict())),
            start = get(s, "start", Dict()), cooldown = get(s, "cooldown", nothing), nstart = get(s, "nstart", 8),
            locals = String.(get(s, "locals", String[])))
end

function _parse_rule(v)
    m = match(r"^(Profile|Marginalize)\((\d+)\)$", v)
    m === nothing && throw(ArgumentError("nuisance rule must be \"Profile(n)\" or \"Marginalize(n)\", got $(repr(v))"))
    return (m[1] == "Profile" ? Profile : Marginalize)(parse(Int, m[2]))
end

_matches(r::Record, filt) =
    (!haskey(filt, "observable") || String(r.observable) in vcat(filt["observable"])) &&
    (!haskey(filt, "cooldown") || r.cooldown in vcat(filt["cooldown"])) &&
    (!haskey(filt, "file") || any(startswith(get(r.source, "file", ""), f) for f in vcat(filt["file"]))) &&
    (!haskey(filt, "target") || Set(String.(r.target)) == Set(vcat(filt["target"]))) &&
    (!haskey(filt, "elements") || issubset(String.(r.target), vcat(filt["elements"])))

"""
    run_plan(tw, plan; records = records(tw), base = :head) -> Vector of `name => Calibration`

Run the stages in order (`plan` is a path or the result of `read_plan`). Each
starts from the device of the one before. A parameter freed for the first time
has its design prior; one freed again has the earlier stage's estimate as its
prior, and the two stages may then not share records (a local parameter keeps its
design prior, and leaves no estimate behind). Nothing is written:
`commit!(tw, result)` writes the whole plan as one version.

A later stage can spoil an earlier one: q1 fitted alone, then its coupling to r1,
which moves the f01 of q1. `shifted_records(result)` lists the records this
happened to, and `commit!` refuses them. Fit such parameters in one stage.
"""
run_plan(tw::Twin, path::AbstractString; kwargs...) = run_plan(tw, read_plan(path); kwargs...)

function run_plan(tw::Twin, stages::AbstractVector; records::AbstractVector{Record} = Twins.records(tw), base = :head)
    base_id = base === :head ? head(tw) : String(base)
    dev, prior = device(tw; version = base_id), device(tw; version = "design")
    design, hash = prior, content_hash(prior)
    used = Dict{Key,Set{Int}}()          # records behind each estimate so far
    out = Pair{String,Calibration}[]
    for st in stages
        idx = findall(r -> _matches(r, st.filter), records)
        isempty(idx) && throw(ArgumentError("stage \"$(st.name)\": no record matches its filter"))
        for k in setdiff(_key.(st.free), _key.(get(st, :locals, String[])))
            isempty(intersect(get(used, k, Set{Int}()), idx)) || throw(ArgumentError(
                "stage \"$(st.name)\" frees $(_name(k)) again on records an earlier stage already used for it; " *
                "that would count them twice"))
        end
        own = get(st, :locals, String[])
        with_design = with_params(prior, Dict{Any,Param}(
            k => _getparam(design, k) for k in _key.(own) if _getparam(design, k) !== nothing))
        cal = calibrate(dev, with_design, records[idx]; st.free, st.spec, st.nuisance, st.start, st.cooldown,
                        st.nstart, locals = own, base_id = isempty(out) ? base_id : "", prior_id = "design", design_hash = hash)
        isempty(cal.undetermined) || throw(ArgumentError(
            "stage \"$(st.name)\" does not determine $(join(cal.undetermined, ", "))"))
        done = Dict{Any,Param}(e.key => _getparam(cal.device, e.key) for e in _kept(cal))
        dev, prior = cal.device, with_params(prior, done)
        for e in _kept(cal)
            union!(get!(used, e.key, Set{Int}()), idx)
        end
        push!(out, st.name => cal)
    end
    return out
end

"""
    shifted_records(result_of_run_plan; tolerance = 3.0) -> Vector

The records that the finished plan no longer describes as the stage that used
them did. Each is predicted with the final parameters (and a stage's `locals`), in the model of its own
stage and of every later stage that models the same elements or more, and is
listed when its pull has moved by more than `tolerance` sigma: `(record, stage,
pull, model, final)`, where `pull` is the one after its own stage and `model`
names the stage whose model gives the pull `final` (NaN when that model has no
answer there).
"""
function shifted_records(stages::AbstractVector{<:Pair{<:AbstractString,Calibration}}; tolerance::Real = 3.0)
    out = @NamedTuple{record::Record, stage::String, pull::Float64, model::String, final::Float64}[]
    put(d, ests) = with_params(d, Dict{Any,Param}(
        e.key => (q = _getparam(d, e.key); Param(Fixed(e.value), q.kind; scope = q.scope)) for e in ests))
    "The device after stage k, with the parameters of the record's own cooldown."
    after(k, r) = put(stages[k].second.device, [e for (_, c) in stages[1:k] for e in _kept(c) if e.cooldown == r.cooldown])
    "The same as the model of `c` sees it."
    seen(d, c, r) = put(d, [e for e in c.estimates if _name(e.key) in c.locals && e.cooldown in (nothing, r.cooldown)])
    for (i, (name, cal)) in enumerate(stages), (r, _, _) in cal.residuals
        # not the pull of the report: with a Profile that one is an average over the fits
        first_ = _pull(seen(after(i, r), cal, r), r, cal)
        final = after(length(stages), r)
        worst = nothing
        for (later, c) in stages[i:end]
            # a model without some of the stage's elements answers another question
            issubset(modelled(cal.spec), modelled(c.spec)) || continue
            pull = _pull(seen(final, c, r), r, c)
            moved = isnan(pull) ? Inf : abs(pull - first_)
            moved > tolerance && (worst === nothing || moved > worst[1]) && (worst = (moved, String(later), pull))
        end
        worst === nothing || push!(out, (record = r, stage = String(name), pull = first_,
                                         model = worst[2], final = worst[3]))
    end
    return out
end

"""(predicted - measured) / sigma of a record for device `dev` in the model of a stage; NaN without an answer."""
function _pull(dev, r::Record, cal::Calibration)
    nodes = _final_nodes(cal, dev)
    try
        q = sum(predict(_fixed(dev, n), r.observable, r.target, r.at, cal.spec) for n in nodes) / length(nodes)
        return (q - r.value) / r.sigma
    catch err
        err isa Union{AmbiguousLabel,NotATransmon} || rethrow()
        return NaN
    end
end

"""The nuisance values a stage's model is evaluated at: its best `Profile` point, all its `Marginalize` ones."""
function _final_nodes(cal::Calibration, dev)
    best = isempty(cal.profile) ? Dict{String,Float64}() : cal.profile[argmax([p.weight for p in cal.profile])].nuisance
    axes = [(_key(k), haskey(best, k) ? [best[k]] : _nodes(rule, _getparam(dev, _key(k)).belief))
            for (k, rule) in sort!(collect(cal.nuisance); by = first)]
    return _grid(axes)
end

function _refuse_shifted(stages)
    bad = shifted_records(stages)
    isempty(bad) && return nothing
    worst = first(sort(bad; by = b -> isnan(b.final) ? -Inf : -abs(b.final - b.pull)), 3)
    say(b) = "$(b.record.observable) $(join(b.record.target, ",")) of stage \"$(b.stage)\" (" *
        (isnan(b.final) ? "no answer" : "$(_g2(b.pull)) sigma there, now $(_g2(b.final))") *
        " in the model of \"$(b.model)\")"
    throw(ArgumentError("the finished plan no longer describes $(length(bad)) record(s) that its stages were " *
        "fitted to: $(join(say.(worst), "; ")). Fit these parameters in one stage " *
        "(records = { elements = [...] }), or pass allow_shifted = true"))
end

# ---------------------------------------------------------------------------
# What a version leaves open
# ---------------------------------------------------------------------------

"""
    sample_devices(tw, version, n; seed = 1) -> Vector{Device}

`n` devices drawn from the uncertainty of a version: every calibrated parameter
from the covariance of the fit it came from, in that version or an ancestor. The
spread of a prediction over them is its uncertainty, correlations included.
Parameters no fit has touched stay at their nominal value, as they did in the fits.

For a question about a frequency itself, `anchor` each draw or use `linear_spread`: see there.
"""
function sample_devices(tw::Twin, version::AbstractString, n::Integer; seed::Integer = 1)
    dev = device(tw; version)
    blocks = map(_blocks(tw, dev, version)) do (ks, C)
        F = eigen(Symmetric(C))
        (ks, [nominal(_getparam(dev, k)) for k in ks], F.vectors * Diagonal(sqrt.(max.(F.values, 0.0))))
    end
    rng = MersenneTwister(seed)
    return map(1:n) do _
        with_params(dev, Dict{Any,Param}(k => begin
                q = _getparam(dev, k)
                lo, hi = _bounds(k, q.belief)
                Param(Fixed(clamp(k[end] == :d ? abs(y) : y, lo, hi)), q.kind; scope = q.scope)
            end for (ks, m, L) in blocks for (k, y) in zip(ks, m .+ L * randn(rng, length(m)))))
    end
end

# ---------------------------------------------------------------------------
# How well a version describes the records
# ---------------------------------------------------------------------------

"""
    version_stages(tw, version) -> Vector

The fits a version is made of, its ancestors' first: `(version, name, spec, free, locals, values,
covariance, chi2_red, n_records, files)`. `free` and `values` are the fitted parameters, a cooldown's own
as "q1.flux_offset@CD3". `files` are the record files it was fitted to, or those of its whole version when that is
all the version says (before 2026-12-29). Empty for the design. A version made without a fit has none of its own.
"""
function version_stages(tw::Twin, version::AbstractString)
    out, v = [], String(version)
    while v != "design"
        info = version_info(tw, v)
        s, spec = info["summary"], get(info, "spec", "")
        parts, here = get(s, "stages", [s]), []
        for (i, b) in enumerate(parts)
            haskey(b, "free") && !isempty(spec) || continue
            name = String(get(b, "name", ""))
            text = spec                                    # "[first] q1=...; r1=... | [second] ..." when staged
            if haskey(s, "stages")
                from = last(findfirst("[$name] ", spec)) + 1
                to = i == length(parts) ? lastindex(spec) : prevind(spec, first(findnext(" | [$(parts[i+1]["name"])] ", spec, from)))
                text = spec[from:to]
            end
            push!(here, (version = v, name, spec = parse_spec(text), free = String.(b["free"]), locals = String.(get(b, "locals", String[])),
                         values = Float64.(b["values"]), covariance = Matrix{Float64}(stack(b["covariance"])), chi2_red = Float64(get(b, "chi2_red", NaN)), n_records = Int(get(b, "n_records", 0)),
                         files = String.(first.(split.(get(b, "files", get(info, "records", String[])), "#"))), whole = !haskey(b, "files")))
        end
        prepend!(out, here)
        v = info["parent"]
    end
    return out
end

function _put(d::Device, names, values)
    new = Dict{Any,Param}(k => (q = _getparam(d, k); Param(Fixed(x), q.kind; q.source, q.scope)) for (k, x) in zip(_key.(names), values))
    return isempty(new) ? d : with_params(d, new)
end

"""
    stage_device(device, stage, cooldown = "") -> Device

`device` as the model of a stage of `version_stages` sees it: with the values of the stage's `locals`,
which stand for what that model leaves out and are not written into a version.
"""
function stage_device(d::Device, stage, cooldown::AbstractString = "")
    mine = [i for (i, n) in enumerate(stage.free) if first(split(n, "@")) in stage.locals && (!occursin("@", n) || endswith(n, "@" * cooldown))]
    return _put(d, first.(split.(stage.free[mine], "@")), stage.values[mine])
end

"""
    usual_spec(device, elements) -> ModelSpec

A model for a question about one element or a pair when no fit names one: a transmon with the resonators it is
coupled to, a resonator with its transmons, two elements with everything that is coupled to both.
"""
function usual_spec(d::Device, elements)
    es = Symbol.(vcat(elements))
    near(e) = [b for c in values(d.couplings) for (a, b) in (c.between, reverse(c.between)) if a == e]
    is_r(e) = element(d, e).type == "resonator"
    others = length(es) == 1 ? filter(x -> is_r(x) != is_r(es[1]), near(es[1])) : setdiff(intersect(near.(es)...), es)
    rep(e) = is_r(e) ? Fock(4) : length(es) == 1 ? Charge(15, 5) : e in es ? Charge(12, 4) : Charge(12, 3)
    return ModelSpec(Dict{Symbol,Representation}(e => rep(e) for e in union(es, others)))
end

"""The devices to average a prediction over: the ends of every modelled ng that is only known as an interval."""
function _over_ng(d::Device, spec::ModelSpec, op::OpPoint)
    open_ = [e for e in sort!(collect(keys(spec.reps))) if hasparam(d, e, :ng) && param(d, e, :ng).belief isa Interval &&
             !(get(op.settings, e, nothing) isa AbstractDict && haskey(op.settings[e], :ng))]
    axes = [((e, :ng), [param(d, e, :ng).belief.lo, param(d, e, :ng).belief.hi]) for e in open_]
    return [_fixed(d, n) for n in _grid(axes)]
end

"""The fitted parameters behind a version, as `sample_devices` takes them: `(keys, covariance)` of every fit."""
function _blocks(tw::Twin, dev::Device, version)
    blocks, seen = [], Set{Key}()
    for s in reverse(version_stages(tw, version))      # newest first: a later fit of a parameter replaces an earlier one
        names = first.(split.(s.free, "@"))
        keep = [j for j in eachindex(names) if !(names[j] in s.locals) && !(_key(names[j]) in seen) &&
                nominal(_getparam(dev, _key(names[j]))) == s.values[j]]              # not another cooldown's value
        isempty(keep) && continue
        union!(seen, _key.(names[keep]))
        push!(blocks, (_key.(names[keep]), s.covariance[keep, keep]))
    end
    return blocks
end

"""
    linear_spread(f, tw, version; elements = nothing, stage = 0) -> Float64, or a vector when `f` gives one

The standard deviation of `f(device)` that the version's covariances give to first order. `elements` limits it to
the parameters of these elements, their couplings and their entries in the flux lines.

With `stage` (an index into `version_stages`), `f` gets the device as that fit's model sees it, `locals` included. A
fit with `locals` has its own covariance for all it freed, and that one is used alone: an Ec from another fit, moved
without the local Ej that made up for it, would move every frequency.

Where f01 is known to kHz but Ec is not, Ec and Ej lie in a narrow bent valley. Devices drawn from the covariance
(`sample_devices`) leave it, and their f01 scatters by tens of MHz; to first order it does not. Along an asymmetry
`d` that the records hardly fix, the covariance is wide on purpose and this is an upper estimate.
"""
function linear_spread(f, tw::Twin, version::AbstractString; elements = nothing, stage::Integer = 0)
    dev, stages = device(tw; version), version_stages(tw, version)
    blocks = _blocks(tw, dev, version)
    stage == 0 && return _spread(f, dev, blocks, elements)
    return _spread(f, stage_device(dev, stages[stage]), _stage_blocks(stages[stage], "", blocks), elements)
end

"""The covariance to use for a question in the model of a stage; `blocks` are those of the whole version."""
function _stage_blocks(s, cooldown, blocks)
    isempty(s.locals) && return blocks
    mine = [j for (j, n) in enumerate(s.free) if !occursin("@", n) || endswith(n, "@" * cooldown)]
    return [(_key.(first.(split.(s.free[mine], "@"))), s.covariance[mine, mine])]
end

function _spread(f, dev::Device, blocks, elements)
    f0 = f(dev)
    var = zero(f0)
    concerns(k) = elements === nothing || (length(k) == 3 ? k[3] in elements : haskey(dev.couplings, k[1]) ? all(in(elements), dev.couplings[k[1]].between) : k[1] in elements)
    for (ks, C) in blocks
        on = findall(concerns, ks)
        g = map(on) do j
            x, q = nominal(_getparam(dev, ks[j])), _getparam(dev, ks[j])
            h = 0.05 * sqrt(C[j, j])
            h == 0 && return zero(f0)
            (f(with_params(dev, Dict{Any,Param}(ks[j] => Param(Fixed(x + h), q.kind; scope = q.scope)))) - f0) / h
        end
        isempty(on) || (var = var .+ max.(0.0, sum(C[a, b] .* g[i] .* g[j] for (i, a) in enumerate(on), (j, b) in enumerate(on))))
    end
    return sqrt.(var)
end

"""
    compare_records(tw, version = head(tw); records = records(tw)) -> Vector

Every record beside what the version predicts for it: `(record, predicted, spread, pull, stage, fitted, verdict,
problem)`.

- `stage` (an index into `version_stages`) is the fit whose model and `locals` are used: the one the record's file was
  fitted in, else the first that holds all its targets. It is 0 when no fit holds them; `usual_spec` then gives the
  model, and the prediction rests on values nobody fitted.
- `pull` is (predicted - value) / sigma, with the record's own sigma, as in the fit.
- `spread` is the uncertainty of the prediction (`linear_spread`), for a record the version was not fitted to.
- `verdict`: `:fits` within 3 sigma; `:off` beyond, and beyond 3 times the spread as well for a record that was not
  fitted; `:unsure` in between: the version does not know it well enough; `:unfitted` when `stage` is 0; `:none`
  without a prediction, and `problem` says why.

An ng known only as an interval is averaged over its ends.
"""
function compare_records(tw::Twin, version::AbstractString = head(tw); records::AbstractVector{Record} = Twins.records(tw))
    dev, stages = device(tw; version), version_stages(tw, version)
    blocks = _blocks(tw, dev, version)
    file(r) = String(get(r.source, "file", ""))
    together = Dict{String,Set{Symbol}}()                       # all targets of a file
    foreach(r -> union!(get!(together, file(r), Set{Symbol}()), r.target), records)
    holds(s, es) = all(e -> haskey(s.spec.reps, e), es)
    function stage_of(r)
        mine = [i for (i, s) in enumerate(stages) if file(r) in s.files && holds(s, r.target)]
        # a version that only lists its files: a scan of a coupler belongs to the fit that holds everything it measured
        whole = [i for i in mine if holds(stages[i], together[file(r)])]
        isempty(whole) || return whole[1], true
        isempty(mine) || return mine[1], true
        return something(findfirst(s -> holds(s, r.target), stages), 0), false
    end
    "The parameters that a cooldown has for itself."
    function own(d, cd)
        for s in stages
            mine = [i for i in eachindex(s.free) if endswith(s.free[i], "@" * cd) && !(first(split(s.free[i], "@")) in s.locals)]
            d = _put(d, first.(split.(s.free[mine], "@")), s.values[mine])
        end
        return d
    end
    return map(records) do r
        i, fitted = stage_of(r)
        spec = i > 0 ? stages[i].spec : usual_spec(dev, r.target)
        seen = own(dev, r.cooldown)
        i > 0 && (seen = stage_device(seen, stages[i], r.cooldown))
        function ask(d)
            ds = _over_ng(d, spec, r.at)
            return sum(predict(x, r.observable, r.target, r.at, spec) for x in ds) / length(ds)
        end
        out(q, s, v, why = "") = (record = r, predicted = q, spread = s, pull = (q - r.value) / r.sigma, stage = i, fitted, verdict = v, problem = why)
        try
            q = ask(seen)
            miss = abs(q - r.value)
            i == 0 && return out(q, NaN, :unfitted)
            fitted && return out(q, 0.0, miss <= 3r.sigma ? :fits : :off)
            s = _spread(ask, seen, _stage_blocks(stages[i], r.cooldown, blocks), collect(keys(spec.reps)))
            return out(q, s, miss <= 3r.sigma ? :fits : miss <= 3 * hypot(r.sigma, s) ? :unsure : :off)
        catch err
            err isa Union{AmbiguousLabel,NotATransmon,ArgumentError} || rethrow()
            return out(NaN, NaN, :none, err isa ArgumentError ? err.msg : sprint(showerror, err))
        end
    end
end

# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------

_g(x) = string(round(x; sigdigits = 6))
_g2(x) = isfinite(x) ? string(round(x; sigdigits = 2)) : "undetermined"
_prior_string(::Nothing) = "unknown"
_prior_string(b::Fixed) = "none (was $(_g(b.value)))"
_prior_string(b::Gaussian) = "$(_g(b.mean)) ± $(_g2(b.sigma))"
_prior_string(b::Interval) = "[$(_g(b.lo)), $(_g(b.hi))]"

Base.show(io::IO, cal::Calibration) =
    print(io, "Calibration(", length(cal.estimates), " parameters, ", length(cal.residuals),
          " records, chi2_red = ", _g2(cal.chi2_red), ")")

function Base.show(io::IO, ::MIME"text/plain", cal::Calibration)
    println(io, "Calibration on ", length(cal.residuals), " records, model ", spec_string(cal.spec))
    println(io, "  chi2: records ", _g(cal.chi2_data), ", priors ", _g(cal.chi2_prior), "; dof ", cal.dof,
            cal.dof > 0 ? "; reduced $(_g(cal.chi2_red))" : " (no test of the model)")
    cal.dof > 0 && cal.chi2_red > 3 && println(io, "  WARNING: the model does not describe the records within ",
            "their sigmas; the uncertainties below are too small")
    println(io, "\n  parameter: estimate ± sigma   (prior)")
    for e in cal.estimates
        println(io, "    ", e.name, ": ", _g(e.value), " ± ", _g2(e.sigma), "   (", _prior_string(e.prior), ")",
                e.at_bound ? "   AT ITS BOUND" : "", _name(e.key) in cal.locals ? "   this model only" : "")
    end
    println(io, "\n  identifiability (below 1, the records say less than the prior):")
    for d in cal.directions
        println(io, "    ", rpad(_g2(d.strength), 10), join(("$(round(c; digits = 2)) $n" for (n, c) in d.components), ", "),
                d.strength < 1 ? "   <- not constrained by the records" : "")
    end
    if !isempty(cal.profile)
        println(io, "\n  profile:")
        for q in cal.profile
            println(io, "    ", join(("$k = $(_g(v))" for (k, v) in sort!(collect(q.nuisance))), ", "), " -> ",
                    join(("$(e.name) = $(_g(v))" for (e, v) in zip(cal.estimates, q.values)), ", "),
                    "; chi2 ", _g(q.chi2_data), ", weight ", round(q.weight; digits = 3))
        end
    end
    println(io, "\n  largest residuals (in sigma):")
    for r in first(sort(cal.residuals; by = r -> -abs(r.pull)), 5)
        println(io, "    ", r.record.observable, " ", join(r.record.target, ","), " [", r.record.cooldown, "]: ",
                _g(r.record.value), " measured, ", _g(r.predicted), " predicted, ", _g2(r.pull))
    end
    for a in cal.alternatives
        println(io, "\n  ANOTHER SOLUTION at chi2 + ", _g2(a.dchi2), ": ",
                join(("$(e.name) = $(_g(v))" for (e, v) in zip(cal.estimates, a.values)), ", "))
    end
    for n in cal.notes
        println(io, "\n  note: ", n)
    end
    print(io, "\n  ", cal.agreeing, " of ", cal.nstart, " starting points reached this solution")
    cal.agreeing == 1 && cal.nstart > 1 &&
        print(io, ": a better one may have been missed, try a larger nstart")
end

"""
    transmon_from(f01, alpha; ng = 0.0, ncut = 20) -> (Ec, Ej)

The transmon (GHz) that has exactly this `f01` and anharmonicity at gate
charge `ng`, from the full charge model. The usual `Ec = -alpha` is about 10%
too large.
"""
function transmon_from(f01::Real, alpha::Real; ng::Real = 0.0, ncut::Int = 20)
    f01 > 0 && alpha < 0 || throw(ArgumentError("need f01 > 0 and alpha < 0, got $f01 and $alpha"))
    d = parse_device(Dict("elements" => Dict("t" => Dict("type" => "transmon",
        "Ec" => -alpha, "Ej" => (f01 - alpha)^2 / (-8alpha), "ng" => ng))))
    rec(o, v) = Record(o, [:t], OpPoint(), v, 1e-6, "none", Dict{String,Any}())
    cal = calibrate(d, d, [rec(:f01, f01), rec(:alpha, alpha)]; free = ["t.Ec", "t.Ej"],
                    spec = ModelSpec(t = Charge(ncut, 4)), nstart = 1)
    return estimate(cal, "t.Ec").value, estimate(cal, "t.Ej").value
end

end # module Inference
