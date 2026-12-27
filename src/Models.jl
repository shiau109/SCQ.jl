"""
    Models

From a device, an operating point and a `ModelSpec` to a Hamiltonian:
`assemble(device, op, spec) -> System`. This is where the factor
2pi enters a Hamiltonian: parameters are cyclic GHz, `System.H0` is in rad/ns, and
rates (`c_ops`) are in 1/ns. See docs/design/digital_twin.md, sec. 3.4, 4, 6.

A `ModelSpec` says which elements are modelled and how (`Charge`, `Duffing`,
`TwoLevel`, `Fock`). It is an argument of every query and never part of the
device, so one device can be seen through several models. A coupling enters
the model when both of its elements are in the spec; an element outside the
spec is not modelled at all.

Coupling convention (sec. 6): a capacitive coupling adds

    H_c / h = g * Q_A * Q_B,

with Q = n - ng for a transmon (Cooper pairs) and Q = i (a^dag - a) for a
resonator.
"""
module Models

using LinearAlgebra
using ..Params
using ..Devices
using ..Controls

export Representation, Charge, Duffing, TwoLevel, Fock, ModelSpec, spec_string, parse_spec,
       modelled, LocalModel, local_model, q01, NotATransmon, System, assemble, bare_index,
       embed

# ---------------------------------------------------------------------------
# Representations and ModelSpec
# ---------------------------------------------------------------------------

abstract type Representation end

"""
    Charge(ncut, nlevels)

A transmon in the exact charge basis |n| <= ncut, diagonalized and truncated
to its lowest `nlevels` eigenstates. The charge operator is the exact one,
projected onto those states.
"""
struct Charge <: Representation
    ncut::Int
    nlevels::Int
    function Charge(ncut::Integer, nlevels::Integer)
        ncut >= 1 || throw(ArgumentError("Charge: ncut must be at least 1, got $ncut"))
        2 <= nlevels <= 2ncut + 1 || throw(ArgumentError(
            "Charge: nlevels must lie in 2:$(2ncut + 1) for ncut = $ncut, got $nlevels"))
        new(ncut, nlevels)
    end
end

"""
    Duffing(nlevels; ncut = 20)

A transmon as a Kerr (Duffing) oscillator with `nlevels` levels. It is matched
to the exact charge model (cutoff `ncut`): f01 and alpha are the exact ones,
the levels are `E_k = f01 k + alpha k (k - 1) / 2`, and the charge operator is
`i q01 (b^dag - b)` with `q01 = |<0|n|1>|` exact. It therefore differs from
`Charge` only above the second level and in the matrix elements; comparing
the two measures that model error.
"""
struct Duffing <: Representation
    nlevels::Int
    ncut::Int
    function Duffing(nlevels::Integer, ncut::Integer)
        nlevels >= 2 || throw(ArgumentError("Duffing: nlevels must be at least 2, got $nlevels"))
        ncut >= 1 || throw(ArgumentError("Duffing: ncut must be at least 1, got $ncut"))
        new(nlevels, ncut)
    end
end
Duffing(nlevels::Integer; ncut::Integer = 20) = Duffing(nlevels, ncut)

"""`TwoLevel(; ncut = 20)` is `Duffing(2; ncut)`: the 0-1 transition of the exact transmon."""
TwoLevel(; ncut::Integer = 20) = Duffing(2; ncut)

"""`Fock(n)`: a resonator in the Fock basis with photon numbers 0:n-1."""
struct Fock <: Representation
    n::Int
    function Fock(n::Integer)
        n >= 2 || throw(ArgumentError("Fock: n must be at least 2, got $n"))
        new(n)
    end
end

_rep_string(r::Charge) = "Charge($(r.ncut),$(r.nlevels))"
_rep_string(r::Duffing) = "Duffing($(r.nlevels),ncut=$(r.ncut))"
_rep_string(r::Fock) = "Fock($(r.n))"
Base.show(io::IO, r::Representation) = print(io, _rep_string(r))

"""Which representations each element type accepts."""
const _ACCEPTS = Dict{String,Tuple}(
    "transmon"         => (Charge, Duffing),
    "tunable_transmon" => (Charge, Duffing),
    "resonator"        => (Fock,),
)

"""
    ModelSpec(; q1 = Charge(15, 6), r1 = Fock(10))
    ModelSpec(:q1 => Charge(15, 6), ...)

The elements to model and the representation of each.
"""
struct ModelSpec
    reps::Dict{Symbol,Representation}
    function ModelSpec(reps::AbstractDict)
        isempty(reps) && throw(ArgumentError("a ModelSpec must model at least one element"))
        new(Dict{Symbol,Representation}(Symbol(k) => v for (k, v) in reps))
    end
end
ModelSpec(pairs::Pair...) = ModelSpec(Dict(pairs...))
ModelSpec(; kwargs...) = ModelSpec(Dict(kwargs))

"""The modelled elements, sorted. This is also the tensor-product order."""
modelled(spec::ModelSpec) = sort!(collect(keys(spec.reps)))

"""A canonical one-line form of the spec, e.g. `"q1=Charge(15,6); r1=Fock(10)"`."""
spec_string(spec::ModelSpec) = join(("$e=$(_rep_string(spec.reps[e]))" for e in modelled(spec)), "; ")

function _parse_rep(s::AbstractString)
    m = match(r"^\s*(\w+)\(\s*([^()]*)\)\s*$", s)
    m === nothing && throw(ArgumentError("not a representation: $(repr(s)); write e.g. Charge(15,6)"))
    args = [strip(replace(a, r"^\s*ncut\s*=" => "")) for a in split(m[2], ","; keepempty = false)]
    n = [tryparse(Int, a) for a in args]
    any(isnothing, n) && throw(ArgumentError("$(repr(s)): the arguments must be integers"))
    kind = m[1]
    kind == "Charge" && length(n) == 2 && return Charge(n...)
    kind == "Duffing" && length(n) in (1, 2) && return Duffing(n...)
    kind == "TwoLevel" && isempty(n) && return TwoLevel()
    kind == "Fock" && length(n) == 1 && return Fock(n...)
    throw(ArgumentError("unknown representation $(repr(s)); use Charge(ncut,nlevels), " *
                        "Duffing(nlevels[,ncut=N]), TwoLevel() or Fock(n)"))
end

"""
    parse_spec("q1=Charge(15,6); r1=Fock(10)")
    parse_spec(Dict("q1" => "Charge(15,6)", "r1" => "Fock(10)"))

A `ModelSpec` from its `spec_string` (as stored in a version) or from a TOML table.
"""
function parse_spec(s::AbstractString)
    parts = [split(p, "="; limit = 2) for p in split(s, ";") if !isempty(strip(p))]
    all(p -> length(p) == 2, parts) || throw(ArgumentError("not a model spec: $(repr(s))"))
    return parse_spec(Dict(String(strip(p[1])) => String(p[2]) for p in parts))
end
parse_spec(t::AbstractDict) =
    ModelSpec(Dict{Symbol,Representation}(Symbol(k) => _parse_rep(v) for (k, v) in t))

Base.:(==)(a::ModelSpec, b::ModelSpec) = a.reps == b.reps
Base.show(io::IO, spec::ModelSpec) = print(io, "ModelSpec(", spec_string(spec), ")")

# ---------------------------------------------------------------------------
# One element: LocalModel
# ---------------------------------------------------------------------------

"""
    LocalModel

One element at one operating point, in its own basis (cyclic GHz):

- `E`: level energies relative to the element's ground state;
- `Q`: the charge operator the couplings use (n - ng for a transmon,
  i (a^dag - a) for a resonator);
- `lower`: the lowering operator, normalized so that `<0|lower|1> = 1`;
- `params`: the parameter values the block was built from (for provenance).
"""
struct LocalModel
    name::Symbol
    rep::Representation
    E::Vector{Float64}
    Q::Matrix{ComplexF64}
    lower::Matrix{ComplexF64}
    params::Dict{Symbol,Float64}
end

"""`|<0|Q|1>|` of an element: the charge matrix element of its 0-1 transition."""
q01(m::LocalModel) = abs(m.Q[1, 2])

Base.length(m::LocalModel) = length(m.E)

"""The parameters a model of element type `type` needs."""
function _needs(type::String)
    type == "transmon" && return [:Ec, :Ej]
    type == "tunable_transmon" && return [:Ec, :Ej_max, :d]
    type == "resonator" && return [:f]
    throw(ArgumentError("no model for element type $type"))
end

_transmon_like(type::String) = type in ("transmon", "tunable_transmon")

"""Ej of a transmon-like element at the physical point (cyclic GHz)."""
function _ej(d::Device, e::Symbol, pp::PhysicalPoint)
    el = element(d, e)
    el.type == "transmon" && return nominal(d, e, :Ej)
    phi = flux(pp, e)
    ejmax = nominal(d, e, :Ej_max)
    asym = nominal(d, e, :d)
    return ejmax * sqrt(cospi(phi)^2 + asym^2 * sinpi(phi)^2)
end

"""The lowest `k` levels in the charge basis: energies (ascending, cyclic GHz) and eigenvectors."""
function _charge_eigen(Ec, Ej, ng, ncut, k)
    n = collect(-ncut:ncut)
    H = SymTridiagonal(4Ec .* (n .- ng) .^ 2, fill(-Ej / 2, 2ncut))
    F = eigen(H, 1:min(k, length(n)))        # only what is used: 8 times faster than all
    return F.values, F.vectors, n
end

"""
    local_model(device, e, point, rep) -> LocalModel

Element `e` at the physical point `point` (from `resolve`) in representation
`rep`. Throws if a needed parameter or physical quantity is undetermined.
"""
function local_model(d::Device, e::Symbol, pp::PhysicalPoint, rep::Representation)
    el = element(d, e)
    accepts = get(_ACCEPTS, el.type, ())
    any(T -> rep isa T, accepts) || throw(ArgumentError(
        "element $e is a $(el.type); it cannot be modelled as $(_rep_string(rep)) " *
        "(accepted: $(join(nameof.(accepts), ", ")))"))
    require(d, [e => _needs(el.type)])
    return _local(d, e, pp, rep)
end

"""
    NotATransmon

Thrown where the 0-1 charge matrix element of a transmon is zero: Ej = 0, a
symmetric SQUID at exactly half a flux quantum.
"""
struct NotATransmon <: Exception
    element::Symbol
    Ej::Float64
    ng::Float64
end

Base.showerror(io::IO, e::NotATransmon) = print(io, "element $(e.element): the 0-1 charge matrix element ",
    "vanishes (Ej = $(e.Ej), ng = $(e.ng)); the transmon model does not apply here")

function _local(d::Device, e::Symbol, pp::PhysicalPoint, rep::Union{Charge,Duffing})
    Ec = nominal(d, e, :Ec)
    Ej = _ej(d, e, pp)
    ngv = ng(pp, e)
    ncut = rep.ncut
    vals, vecs, n = _charge_eigen(Ec, Ej, ngv, ncut, rep isa Charge ? rep.nlevels : 3)
    params = Dict(:Ec => Ec, :Ej => Ej, :ng => ngv)
    haskey(pp.values[e], :flux) && (params[:flux] = flux(pp, e))

    if rep isa Charge
        k = rep.nlevels
        U = vecs[:, 1:k]
        E = vals[1:k] .- vals[1]
        Q = ComplexF64.(U' * Diagonal(n .- ngv) * U)
Q = (Q + Q') / 2
# Fix the arbitrary signs of the eigenvectors so that every <j|Q|j+1> >= 0. `Q` then
# agrees with `lower`, and it varies smoothly with flux (Dynamics interpolates it).
s = ones(k)
for j in 1:k-1
    s[j + 1] = real(Q[j, j + 1]) < 0 ? -s[j] : s[j]
end
Q = s .* Q .* s'
amp = [abs(Q[j, j + 1]) for j in 1:k-1]
        amp[1] > 0 || throw(NotATransmon(e, Ej, ngv))
        lower = zeros(ComplexF64, k, k)
        for j in 1:k-1
            lower[j, j + 1] = amp[j] / amp[1]
        end
        return LocalModel(e, rep, E, Q, lower, params)
    else
        length(vals) >= 3 || throw(ArgumentError(
            "Duffing for $e: ncut = $ncut gives fewer than 3 levels; alpha needs 3"))
        f01 = vals[2] - vals[1]
        alpha = (vals[3] - vals[2]) - f01
        n01 = abs(dot(vecs[:, 1], (n .- ngv) .* vecs[:, 2]))
        k = rep.nlevels
        E = [f01 * j + alpha * j * (j - 1) / 2 for j in 0:k-1]
        b = _destroy(k)
        Q = 1im * n01 .* (b' - b)
        params[:f01] = f01
        params[:alpha] = alpha
        return LocalModel(e, rep, E, Matrix{ComplexF64}(Q), Matrix{ComplexF64}(b), params)
    end
end

function _local(d::Device, e::Symbol, pp::PhysicalPoint, rep::Fock)
    f = nominal(d, e, :f)
    a = _destroy(rep.n)
    E = f .* collect(0:rep.n-1)
    Q = 1im .* (a' - a)
    return LocalModel(e, rep, E, Matrix{ComplexF64}(Q), Matrix{ComplexF64}(a), Dict(:f => f))
end

_destroy(n::Int) = diagm(1 => sqrt.(1.0:n-1))

# ---------------------------------------------------------------------------
# The composite: System
# ---------------------------------------------------------------------------

"""
    System

The modelled part of the chip at one operating point.

- `elements`, `dims`: the tensor-product order (sorted names) and the
  dimension of each factor. Basis states are products of the local levels
  (`bare_index`).
- `locals`: the `LocalModel` of each element.
- `couplings`: the couplings in the model (both ends modelled).
- `H0`: the static Hamiltonian in rad/ns (= 2pi x cyclic GHz).
- `c_ops`, `c_labels`: collapse operators sqrt(rate) x op, rates in 1/ns;
  empty unless `assemble(...; dissipation = true)`.
- `drives`: the drives of the operating point (used by the time-dependent
  solvers, not by `H0`).
- `device`, `point`, `spec`: what it was built from.
"""
struct System
    elements::Vector{Symbol}
    dims::Vector{Int}
    locals::Dict{Symbol,LocalModel}
    couplings::Vector{Symbol}
    H0::Matrix{ComplexF64}
    c_ops::Vector{Matrix{ComplexF64}}
    c_labels::Vector{String}
    drives::Vector{Drive}
    device::Device
    point::PhysicalPoint
    spec::ModelSpec
end

"""
    embed(sys, e, A)

Local operator `A` of element `e` as an operator on the whole system
(`I ⊗ ... ⊗ A ⊗ ... ⊗ I`, in `sys.elements` order).
"""
embed(sys::System, e::Symbol, A::AbstractMatrix) = _embed(sys.dims, Dict(_position(sys, e) => A))

function _embed(dims::Vector{Int}, ops::Dict{Int,<:AbstractMatrix})
    out = ones(ComplexF64, 1, 1)
    for (k, dk) in enumerate(dims)
        A = get(ops, k, nothing)
        out = kron(out, A === nothing ? Matrix{ComplexF64}(I, dk, dk) : A)
    end
    return out
end

function _position(sys::System, e::Symbol)
    k = findfirst(==(e), sys.elements)
    k === nothing && throw(ArgumentError(
        "element $e is not in the model; modelled: $(join(sys.elements, ", "))"))
    return k
end

"""
    bare_index(sys, levels) -> Int

Index of the bare product state with the given local levels (0-based), e.g.
`bare_index(sys, Dict(:q1 => 1))`; unlisted elements are in level 0.
"""
function bare_index(sys::System, levels::AbstractDict)
    idx = 1
    stride = 1
    lv = Dict{Symbol,Int}(Symbol(k) => Int(v) for (k, v) in levels)
    for e in keys(lv)
        _position(sys, e)
    end
    for k in length(sys.elements):-1:1
        e, dk = sys.elements[k], sys.dims[k]
        l = get(lv, e, 0)
        0 <= l < dk || throw(ArgumentError(
            "level $l of $e is outside its model ($(_rep_string(sys.locals[e].rep)) has levels 0:$(dk - 1))"))
        idx += l * stride
        stride *= dk
    end
    return idx
end

"""
    assemble(device, op, spec; dissipation = false) -> System

The Hamiltonian of the elements in `spec` at operating point `op`:

    H0 / 2pi = sum_e H_e + sum_c g_c Q_A Q_B        (cyclic GHz; H0 is in rad/ns)

All missing parameters of the modelled elements and couplings are reported in
one error.

With `dissipation = true` the collapse operators are added, and their rates
become required:

- transmon: `sqrt(1/T1) * lower` and `sqrt(2/Tphi) * N`
  (so the 0-1 coherence decays at 1/(2 T1) + 1/Tphi);
- resonator: `sqrt(2pi (kappa_int + kappa_ext)) * a` (kappa is the cyclic FWHM).
"""
function assemble(d::Device, op::OpPoint, spec::ModelSpec; dissipation::Bool = false)
    els = modelled(spec)
    for e in els
        haskey(d.elements, e) || throw(ArgumentError(
            "the spec models $e, which is not an element of the device; elements: " *
            join(element_names(d), ", ")))
    end
    cps = [c for c in coupling_names(d) if all(in(els), d.couplings[c].between)]

    needs = Pair{Symbol,Vector{Symbol}}[e => _needs(element(d, e).type) for e in els]
    append!(needs, [c => [:g] for c in cps])
    if dissipation
        for e in els
            push!(needs, e => (_transmon_like(element(d, e).type) ? [:T1, :Tphi] : [:kappa_int, :kappa_ext]))
        end
    end
    require(d, needs)

    pp = resolve(d, op)
    locals = Dict{Symbol,LocalModel}(e => local_model(d, e, pp, spec.reps[e]) for e in els)
    dims = [length(locals[e]) for e in els]
    pos = Dict(e => k for (k, e) in enumerate(els))

    H = zeros(ComplexF64, prod(dims), prod(dims))
    for e in els
        H .+= _embed(dims, Dict(pos[e] => Diagonal(ComplexF64.(locals[e].E))))
    end
    for c in cps
        a, b = d.couplings[c].between
        g = nominal(d, c, :g)
        H .+= g .* _embed(dims, Dict(pos[a] => locals[a].Q, pos[b] => locals[b].Q))
    end
    H = 2pi .* (H + H') ./ 2

    c_ops = Matrix{ComplexF64}[]
    c_labels = String[]
    if dissipation
        for e in els
            m = locals[e]
            if _transmon_like(element(d, e).type)
                N = Diagonal(ComplexF64.(0:length(m)-1))
                push!(c_ops, sqrt(1 / nominal(d, e, :T1)) .* _embed(dims, Dict(pos[e] => m.lower)))
                push!(c_labels, "$e:T1")
                push!(c_ops, sqrt(2 / nominal(d, e, :Tphi)) .* _embed(dims, Dict(pos[e] => N)))
                push!(c_labels, "$e:Tphi")
            else
                kappa = nominal(d, e, :kappa_int) + nominal(d, e, :kappa_ext)
                push!(c_ops, sqrt(2pi * kappa) .* _embed(dims, Dict(pos[e] => m.lower)))
                push!(c_labels, "$e:kappa")
            end
        end
    end
    return System(els, dims, locals, cps, H, c_ops, c_labels, pp.drives, d, pp, spec)
end

function Base.show(io::IO, sys::System)
    print(io, "System(", join(("$e:$(_rep_string(sys.locals[e].rep))" for e in sys.elements), " ⊗ "),
          "; dim ", size(sys.H0, 1), "; couplings ", isempty(sys.couplings) ? "none" : join(sys.couplings, ", "), ")")
end

end # module Models
