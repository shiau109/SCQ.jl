"""
    Observables

What the twin predicts for a measurement: `predict(device, observable,
target, op, spec)`. One definition per observable, shared with the importer
tables (docs/design/digital_twin.md, sec. 3.5 and 9). Results are in the
canonical unit of the observable's kind (`Records.OBSERVABLE_KIND`): cyclic
GHz or ns.

Spectral observables are DRESSED: they are differences of eigenvalues of the
modelled system, so what is in the spec decides what dresses them (model only
`q1` for the bare transmon; add `r1` to include its Lamb shift). A dressed
eigenstate is named by the bare product state it overlaps most, and only when
that overlap is at least `min_overlap` (default `MIN_OVERLAP = 0.6`);
otherwise `AmbiguousLabel` is thrown: the model is at or near an avoided
crossing, where the name has no meaning. Any `min_overlap` above 1/2 makes
the naming one-to-one; the default also refuses states that are nearly half
and half (at exact resonance the two overlaps are 0.500007 and 0.499992, and
which state gets the name is then an accident).

| observable | target | definition |
|---|---|---|
| `f01`   | transmon q   | E(q=1) - E(0) |
| `f12`   | transmon q   | E(q=2) - E(q=1) |
| `alpha` | transmon q   | f12 - f01 |
| `f_r`   | resonator r  | E(r=1) - E(0) |
| `chi`   | [q, r]       | (f_r(q=0) - f_r(q=1)) / 2: HALF the shift, scqat's sign |
| `zz`    | [a, b]       | E(a=1,b=1) - E(a=1) - E(b=1) + E(0) |
| `g01`   | [a, b]       | g * |<0|Q_a|1>| * |<0|Q_b|1>| (local, not dressed) |
| `kappa` | resonator r  | kappa_int + kappa_ext (cyclic FWHM; not dressed) |
| `T1`    | transmon q   | the T1 parameter |

`E(...)` is a dressed energy; every element not named is in its ground state,
or in the state given by the keyword `given` (e.g. `f_r` of r1 with q1
excited: `given = (q1 = 1,)`). `chi` takes its transmon and its resonator in
either order.
"""
module Observables

using LinearAlgebra
using ..Params
using ..Devices
using ..Controls
using ..Records: OBSERVABLE_KIND
using ..Models

export Spectrum, diagonalize, dressed_index, dressed_energy, AmbiguousLabel, MIN_OVERLAP,
       predict, PREDICTABLE

# ---------------------------------------------------------------------------
# Spectrum and dressed labels
# ---------------------------------------------------------------------------

"""
    Spectrum

The eigen-decomposition of a `System`: `E` (cyclic GHz, ascending, absolute)
and the eigenvectors `V` (columns), in the system's bare product basis.
"""
struct Spectrum
    sys::System
    E::Vector{Float64}
    V::Matrix{ComplexF64}
end

"""`diagonalize(sys) -> Spectrum`; energies are converted back to cyclic GHz."""
function diagonalize(sys::System)
    F = eigen(Hermitian(sys.H0))
    return Spectrum(sys, F.values ./ 2pi, F.vectors)
end

"""The default least overlap for naming a dressed state (see the module docs)."""
const MIN_OVERLAP = 0.6

"""A dressed state that cannot be named: no eigenstate overlaps it by `min_overlap`."""
struct AmbiguousLabel <: Exception
    label::String
    overlap::Float64
    min_overlap::Float64
end

Base.showerror(io::IO, e::AmbiguousLabel) = print(io,
    "the dressed state $(e.label) is ambiguous: its best overlap with an eigenstate is ",
    "$(round(e.overlap; digits = 3)), below $(e.min_overlap). The model is at or near an ",
    "avoided crossing involving this state, where the label has no meaning.")

_label(levels) = isempty(levels) ? "|ground>" :
    "|" * join(("$k=$v" for (k, v) in sort!(collect(levels); by = first)), ",") * ">"

function _check_min_overlap(m::Real)
    0.5 < m <= 1 || throw(ArgumentError(
        "min_overlap must lie in (0.5, 1] so that dressed states are named one-to-one, got $m"))
    return Float64(m)
end

"""
    dressed_index(sp, levels; min_overlap = MIN_OVERLAP) -> (index, overlap)

The eigenstate whose largest bare component is the product state `levels`
(e.g. `Dict(:q1 => 1)`; unlisted elements in level 0). Throws
`AmbiguousLabel` when that overlap is below `min_overlap`.
"""
function dressed_index(sp::Spectrum, levels::AbstractDict; min_overlap::Real = MIN_OVERLAP)
    m = _check_min_overlap(min_overlap)
    b = bare_index(sp.sys, levels)
    w = abs2.(@view sp.V[b, :])
    k = argmax(w)
    w[k] >= m || throw(AmbiguousLabel(_label(levels), w[k], m))
    return k, w[k]
end

"""The dressed energy of the state `levels`, relative to the dressed ground state (cyclic GHz)."""
function dressed_energy(sp::Spectrum, levels::AbstractDict; min_overlap::Real = MIN_OVERLAP)
    k, _ = dressed_index(sp, levels; min_overlap)
    k0, _ = dressed_index(sp, Dict{Symbol,Int}(); min_overlap)
    return sp.E[k] - sp.E[k0]
end

# ---------------------------------------------------------------------------
# predict
# ---------------------------------------------------------------------------

const _SPECTRAL = (:f01, :f12, :alpha, :f_r, :chi, :zz)
const _LOCAL = (:g01, :kappa, :T1)

"""The observables `predict` knows (a subset of `Records.OBSERVABLE_KIND`)."""
const PREDICTABLE = (_SPECTRAL..., _LOCAL...)

const _NOT_YET = Dict(
    :T2star => "T2star needs a dephasing-noise model, which is not part of v1",
    :T2echo => "T2echo needs a dephasing-noise model, which is not part of v1",
)

"""Expected target count and element types of each observable."""
const _TARGET = Dict(
    :f01   => (1, ("transmon", "tunable_transmon")),
    :f12   => (1, ("transmon", "tunable_transmon")),
    :alpha => (1, ("transmon", "tunable_transmon")),
    :T1    => (1, ("transmon", "tunable_transmon")),
    :f_r   => (1, ("resonator",)),
    :kappa => (1, ("resonator",)),
    :chi   => (2, ("transmon", "tunable_transmon", "resonator")),
    :zz    => (2, ("transmon", "tunable_transmon")),
    :g01   => (2, ("transmon", "tunable_transmon", "resonator")),
)

_targets(t::Symbol) = [t]
_targets(t::AbstractString) = [Symbol(t)]
_targets(t) = Symbol.(collect(t))

function _check(d::Device, obs::Symbol, targets::Vector{Symbol})
    haskey(_NOT_YET, obs) && throw(ArgumentError("cannot predict $obs yet: $(_NOT_YET[obs])"))
    obs in PREDICTABLE || throw(ArgumentError(
        "unknown observable $obs; predictable: $(join(PREDICTABLE, ", "))"))
    n, types = _TARGET[obs]
    length(targets) == n || throw(ArgumentError(
        "$obs takes $n target$(n == 1 ? "" : "s"), got $(length(targets)): $(join(targets, ", "))"))
    allunique(targets) || throw(ArgumentError("$obs: the targets must be distinct, got $(join(targets, ", "))"))
    for t in targets
        ty = element(d, t).type
        ty in types || throw(ArgumentError("$obs is not defined for $t, a $ty (it takes $(join(types, " or ")))"))
    end
    obs == :chi && count(t -> element(d, t).type == "resonator", targets) != 1 &&
        throw(ArgumentError("chi takes one transmon and one resonator, got $(join(targets, ", "))"))
end

_given(g::NamedTuple) = Dict{Symbol,Int}(k => Int(v) for (k, v) in pairs(g))
_given(g::AbstractDict) = Dict{Symbol,Int}(Symbol(k) => Int(v) for (k, v) in g)
_given(::Tuple{}) = Dict{Symbol,Int}()

"""
    predict(device, obs, target, op, spec; given = (), min_overlap = MIN_OVERLAP) -> Float64
    predict(sys::System, obs, target; given, min_overlap)
    predict(sp::Spectrum, obs, target; given, min_overlap)

The model's value of observable `obs` (a Symbol, see the module docs) for
`target` (an element name, or two for `zz` / `g01`) at operating point `op`,
in the canonical unit of its kind. Reuse a `Spectrum` to predict several
observables of one operating point with one diagonalization.
"""
predict(d::Device, obs::Symbol, target, op::OpPoint, spec::ModelSpec; kwargs...) =
    predict(assemble(d, op, spec), obs, target; kwargs...)

function predict(sys::System, obs::Symbol, target; kwargs...)
    obs in _SPECTRAL && return predict(diagonalize(sys), obs, target; kwargs...)
    targets = _targets(target)
    _check(sys.device, obs, targets)
    return _local(sys, obs, targets)
end

function predict(sp::Spectrum, obs::Symbol, target; given = (), min_overlap::Real = MIN_OVERLAP)
    sys = sp.sys
    targets = _targets(target)
    _check(sys.device, obs, targets)
    obs in _LOCAL && return _local(sys, obs, targets)

    base = _given(given)
    for t in targets
        haskey(base, t) && throw(ArgumentError("$obs: target $t also appears in `given`"))
    end
    E(extra...) = dressed_energy(sp, merge(base, Dict{Symbol,Int}(extra...)); min_overlap)
    t = targets[1]
    obs == :f01 && return E(t => 1) - E()
    obs == :f12 && return E(t => 2) - E(t => 1)
    obs == :alpha && return (E(t => 2) - E(t => 1)) - (E(t => 1) - E())
    obs == :f_r && return E(t => 1) - E()
    if obs == :chi                       # (f_r(q=0) - f_r(q=1)) / 2
        a, b = targets
        return (E(a => 1) + E(b => 1) - E() - E(a => 1, b => 1)) / 2
    end
    if obs == :zz
        a, b = targets
        return E(a => 1, b => 1) - E(a => 1) - E(b => 1) + E()
    end
    error("unreachable: $obs")
end

function _local(sys::System, obs::Symbol, targets::Vector{Symbol})
    d = sys.device
    if obs == :g01
        a, b = targets
        cs = [c for c in coupling_names(d) if Set(d.couplings[c].between) == Set((a, b))]
        isempty(cs) && throw(ArgumentError("g01: no coupling between $a and $b in the device"))
        length(cs) == 1 || throw(ArgumentError("g01: several couplings between $a and $b: $(join(cs, ", "))"))
        for t in targets
            haskey(sys.locals, t) || throw(ArgumentError(
                "g01: $t is not in the model; add it to the spec (its charge matrix element is needed)"))
        end
        return nominal(d, cs[1], :g) * q01(sys.locals[a]) * q01(sys.locals[b])
    elseif obs == :kappa
        r = targets[1]
        require(d, [r => [:kappa_int, :kappa_ext]])
        return nominal(d, r, :kappa_int) + nominal(d, r, :kappa_ext)
    elseif obs == :T1
        q = targets[1]
        require(d, [q => [:T1]])
        return nominal(d, q, :T1)
    end
    error("unreachable: $obs")
end

# Every predictable observable must have a declared unit kind.
@assert all(o -> haskey(OBSERVABLE_KIND, o), PREDICTABLE)

end # module Observables
