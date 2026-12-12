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
- The covariance is the Laplace approximation at the optimum. It trusts the
  records' sigmas and the model: when `chi2_red` is well above 1, the quoted
  uncertainties are too small.
"""
module Inference

using LinearAlgebra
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

export transmon_from, Profile, Marginalize, Calibration, Estimate, calibrate, estimate, run_plan, read_plan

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

"""Weighted residuals (records, then priors); `nothing` where a dressed state has no name."""
function _residuals(p::Problem, x)
    pred = try
        _predictions(p, x)
    catch err
        err isa AmbiguousLabel || rethrow()
        return nothing
    end
    data = [(q - r.value) / r.sigma for (q, r) in zip(pred, p.records)]
    return vcat(data, [(xi - s.mean) / s.sigma for (xi, s) in zip(x, p.slots) if _hasprior(s)])
end

"""
Jacobian of `R(x)` with respect to `x / scale`, by central differences; `r0 = R(x)`.
`R` returns `nothing` where a dressed state has no name.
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
        rp === nothing && (rp = r0; xp = x)      # one-sided next to an unnameable state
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

"""Information of the posterior in scaled parameters below which a direction counts as undetermined
(its uncertainty would exceed 100 times the parameter's natural size)."""
const _MIN_INFO = 1e-4

"""Posterior covariance (physical units); infinite variance for undetermined parameters."""
function _covariance(p::Problem, sol::Solution)
    F = eigen(Symmetric(sol.J' * sol.J))
    scale = [s.scale for s in p.slots]
    ok = F.values .>= _MIN_INFO
    V = F.vectors[:, ok]
    C = V * Diagonal(1 ./ F.values[ok]) * V'
    C = scale .* C .* scale'
    for k in findall(.!ok), j in eachindex(scale)
        abs(F.vectors[j, k]) > 1e-3 && (C[j, j] = Inf)
    end
    return (C + C') / 2
end

struct Fit
    best::Solution
    cov::Matrix{Float64}
    agreeing::Int                     # starts that ended at the best solution
    alternatives::Vector{Tuple{Vector{Float64},Float64}}   # other solutions within delta chi2 < 9
end

function _fit(p::Problem, starts)
    sols = Solution[s for s in (_minimize(p, x) for x in starts) if s !== nothing]
    if isempty(sols)
        _predictions(p, starts[1])    # throws the AmbiguousLabel that stopped it
        error("no starting point could be evaluated")
    end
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

- `device`: the base device with the estimates put in (as `Gaussian`);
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
- `cooldown`: which cooldown's values go into the device, needed when the
  records span several and a `:cooldown` parameter is free;
- `nstart`: how many starting points to try (default 8). f01 is periodic in
  flux, so one start can end in a wrong minimum.

`prior` may be a version instead of the design only if none of the records
went into that version or its ancestors.
"""
function calibrate(base::Device, prior::Device, recs::AbstractVector{Record};
                   free, spec::ModelSpec, nuisance = Dict(), start = Dict(),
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
    fits, preds = Fit[], Vector{Float64}[]
    for (i, node) in enumerate(nodes)
        p = problem(isempty(node) ? base : _fixed(base, node))
        x0 = i == 1 ? [s.x0 for s in slots] : fits[end].best.x
        push!(fits, _fit(p, i == 1 ? _starts(p, x0, nstart) : [x0]))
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
        for (e, s) in zip(est, slots) if e.cooldown === nothing || e.cooldown == cooldown))

    return Calibration(dev, est, cov,
        [(record = r, predicted = q, pull = (q - r.value) / r.sigma) for (r, q) in zip(recs, pred)],
        chi2_data, chi2_prior, dof, dof > 0 ? (chi2_data + chi2_prior) / dof : NaN,
        directions, [e.name for e in est if !isfinite(e.sigma)],
        isempty(nodes[1]) ? [] : [(nuisance = Dict(_name(k) => v for (k, v) in node), values = f.best.x,
                                   chi2_data = c, weight = wi) for (node, f, c, wi) in zip(nodes, fits, chi2s, w)],
        [(values = a, dchi2 = dc) for (a, dc) in fits[1].alternatives],
        nstart, fits[1].agreeing, spec, Dict(_name(k) => r for (k, r) in nuis),
        String(base_id), String(prior_id), String(design_hash),
        vcat(_notes(base, spec, keys_, nuis, cooldowns), nf > 1 && 1 / sum(abs2, w) < 1.5 ?
            ["the records single out one Profile point; use a finer grid, or free the nuisance parameter"] : String[]))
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
    return commit!(tw, _stamped(tw, cal.device, cal.estimates); method, parent,
                   records = [r.record for r in cal.residuals], spec = spec_string(cal.spec),
                   summary = _summary(cal), notes, set_head)
end

"""
    commit!(tw, result_of_run_plan; notes = "", set_head = true) -> id

Write a staged calibration as one version, with the records and the summary of every stage.
"""
function commit!(tw::Twin, stages::AbstractVector{<:Pair{<:AbstractString,Calibration}};
                 notes::AbstractString = "", set_head::Bool = true)
    isempty(stages) && throw(ArgumentError("an empty plan"))
    cals = last.(stages)
    cals[1].design_hash == content_hash(device(tw; version = "design")) || throw(ArgumentError(
        "design.toml has changed since this calibration; calibrate again"))
    ests = reduce(vcat, [c.estimates for c in cals])
    return commit!(tw, _stamped(tw, cals[end].device, ests); method = "calibrate:wls:staged",
                   parent = cals[1].base, records = [r.record for c in cals for r in c.residuals],
                   spec = join(("[$n] $(spec_string(c.spec))" for (n, c) in stages), " | "),
                   summary = Dict("stages" => [merge(_summary(c), Dict("name" => n)) for (n, c) in stages]),
                   notes, set_head)
end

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
    isempty(cal.nuisance) || (summary["nuisance"] = Dict(k => _rule_string(r) for (k, r) in cal.nuisance))
    return summary
end

# ---------------------------------------------------------------------------
# Staged plans
# ---------------------------------------------------------------------------

const _STAGE_KEYS = ("name", "free", "records", "spec", "nuisance", "start", "cooldown", "nstart")

"""
    read_plan(path) -> Vector of stages

A staged calibration plan:

    [[stage]]
    name     = "q1 alone"
    free     = ["q1.Ec", "q1.Ej_max"]
    spec     = { q1 = "Charge(15,6)" }
    records  = { target = "q1", observable = ["f01", "alpha"] }   # filters; omit for all
    nuisance = { "q1.ng" = "Profile(5)" }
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
    bad = setdiff(keys(filt), ("observable", "target", "cooldown"))
    isempty(bad) || throw(ArgumentError("$where: unknown record filter(s) $(join(sort!(collect(bad)), ", "))"))
    return (name = String(get(s, "name", where)), free = String.(s["free"]), spec = parse_spec(s["spec"]),
            filter = filt, nuisance = Dict(k => _parse_rule(v) for (k, v) in get(s, "nuisance", Dict())),
            start = get(s, "start", Dict()), cooldown = get(s, "cooldown", nothing), nstart = get(s, "nstart", 8))
end

function _parse_rule(v)
    m = match(r"^(Profile|Marginalize)\((\d+)\)$", v)
    m === nothing && throw(ArgumentError("nuisance rule must be \"Profile(n)\" or \"Marginalize(n)\", got $(repr(v))"))
    return (m[1] == "Profile" ? Profile : Marginalize)(parse(Int, m[2]))
end

_matches(r::Record, filt) =
    (!haskey(filt, "observable") || String(r.observable) in vcat(filt["observable"])) &&
    (!haskey(filt, "cooldown") || r.cooldown in vcat(filt["cooldown"])) &&
    (!haskey(filt, "target") || Set(String.(r.target)) == Set(vcat(filt["target"])))

"""
    run_plan(tw, plan; records = records(tw), base = :head) -> Vector of `name => Calibration`

Run the stages in order (`plan` is a path or the result of `read_plan`). Each
starts from the device of the one before. A parameter freed for the first time
has its design prior; one freed again has the earlier stage's estimate as its
prior, and the two stages may then not share records. Nothing is written:
`commit!(tw, result)` writes the whole plan as one version.
"""
run_plan(tw::Twin, path::AbstractString; kwargs...) = run_plan(tw, read_plan(path); kwargs...)

function run_plan(tw::Twin, stages::AbstractVector; records::AbstractVector{Record} = Twins.records(tw), base = :head)
    base_id = base === :head ? head(tw) : String(base)
    dev, prior = device(tw; version = base_id), device(tw; version = "design")
    hash = content_hash(prior)
    used = Dict{Key,Set{Int}}()          # records behind each estimate so far
    out = Pair{String,Calibration}[]
    for st in stages
        idx = findall(r -> _matches(r, st.filter), records)
        isempty(idx) && throw(ArgumentError("stage \"$(st.name)\": no record matches its filter"))
        for k in _key.(st.free)
            isempty(intersect(get(used, k, Set{Int}()), idx)) || throw(ArgumentError(
                "stage \"$(st.name)\" frees $(_name(k)) again on records an earlier stage already used for it; " *
                "that would count them twice"))
        end
        cal = calibrate(dev, prior, records[idx]; st.free, st.spec, st.nuisance, st.start, st.cooldown,
                        st.nstart, base_id = isempty(out) ? base_id : "", prior_id = "design", design_hash = hash)
        isempty(cal.undetermined) || throw(ArgumentError(
            "stage \"$(st.name)\" does not determine $(join(cal.undetermined, ", "))"))
        done = Dict{Any,Param}(e.key => _getparam(cal.device, e.key) for e in cal.estimates)
        dev, prior = cal.device, with_params(prior, done)
        for e in cal.estimates
            union!(get!(used, e.key, Set{Int}()), idx)
        end
        push!(out, st.name => cal)
    end
    return out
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
                e.at_bound ? "   AT ITS BOUND" : "")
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
