"""
    Readout

A readout resonator as its line sees it, with or without a Purcell filter of its own, the pulses that
drive it, and the sections `[pulse]` and `[field.<resonator>]` with which a task describes both.
Frequencies are cyclic GHz (line widths as full widths), times ns.

Not exported by SCQ: `using SCQ.Readout: Resonator, Shape, ...`.
"""
module Readout

using LinearAlgebra
using ..Devices, ..Params, ..Models, ..Observables
using ..Cases: check_keys

export Resonator, Shape, motion, resonance, behind_filter, height, wave, filling, resonator_of, read_shape, SHAPE_KEYS

"""
A readout resonator as the line sees it: `f0`, `f1`: where it answers with its qubit in 0 and in 1; `kappa`: its line width, all
into the line but `kappa_int`. With a Purcell filter of its own `(; freq, kappa, j)` between resonator and line, `kappa` is what the
filter gives and is not used.
"""
struct Resonator
    f0::Float64
    f1::Float64
    kappa::Float64
    kappa_int::Float64
    filter::Union{Nothing,NamedTuple{(:freq, :kappa, :j),NTuple{3,Float64}}}
end

"""
    motion(r, state, f_tone) -> (M, in)

`dx/dt = M x + in b(t)` in the frame of the tone; `x[1]` is the resonator's field, `x[2]` the filter's, and `b` the wave on the line
(photons per ns, square root). `bare`: the resonator's own frequency when there is a filter (see `behind_filter`).
"""
function motion(r::Resonator, f, f_tone)
    w = 2pi
    if r.filter === nothing
        return fill(-w * (im * (f - f_tone) + r.kappa / 2), 1, 1), [complex(sqrt(w * (r.kappa - r.kappa_int)))]
    end
    p = r.filter
    M = -w .* ComplexF64[im*(f-f_tone)+r.kappa_int/2 im*p.j; im*p.j im*(p.freq-f_tone)+p.kappa/2]
    return M, ComplexF64[0, sqrt(w * p.kappa)]
end

"""The resonance (frequency, line width) of a resonator of bare frequency `f` behind its filter: the pole that is mostly resonator."""
function resonance(f, p, kappa_int = 0.0)
    F = eigen(ComplexF64[f-im*kappa_int/2 p.j; p.j p.freq-im*p.kappa/2])
    i = argmax(abs2.(F.vectors[1, :]) ./ vec(sum(abs2, F.vectors; dims = 1)))
    return real(F.values[i]), -2imag(F.values[i])
end

"""The bare frequency whose resonance behind the filter is seen at `f`."""
function behind_filter(f, p, kappa_int = 0.0)
    x = f
    for _ in 1:200
        miss = f - resonance(x, p, kappa_int)[1]
        x += miss
        abs(miss) < 1e-12 && return x
    end
    throw(ArgumentError("no resonator behind a filter at $(p.freq) GHz (width $(p.kappa), j $(p.j)) is seen at $f GHz"))
end

"""
A readout pulse of `length` ns, its edges raised cosines of `edge` ns inside it. The first `ringup` ns are at `ringup_ratio` times
the plateau, the last `ringdown` ns at `ringdown_ratio` times it: SCQO's readout knobs.
"""
Base.@kwdef struct Shape
    length::Float64
    edge::Float64 = 1.0
    ringup::Float64 = 0.0
    ringup_ratio::Float64 = 1.0
    ringdown::Float64 = 0.0
    ringdown_ratio::Float64 = 1.0
end

function height(p::Shape, t)
    rise(x) = p.edge == 0 ? float(x >= 0) : (1 - cospi(clamp(x / p.edge, 0, 1))) / 2
    up = p.ringup == 0 ? rise(t) : p.ringup_ratio * rise(t) + (1 - p.ringup_ratio) * rise(t - p.ringup)
    fall(x) = rise(x + p.edge)                              # over when its time has come
    down = p.ringdown == 0 ? fall(t - p.length) :
           (1 - p.ringdown_ratio) * fall(t - p.length + p.ringdown) + p.ringdown_ratio * fall(t - p.length)
    return up - down
end

"""The wave of a steady tone that puts `photons` into `r` with its qubit in 0 (photons per ns, square root)."""
function wave(r::Resonator, f_tone, photons)
    M, input = motion(r, r.f0, f_tone)
    return sqrt(photons) / abs((M \ input)[1])
end

"""
    filling(r, state, f_tone, b, shape; stop, dt) -> field at dt, 2 dt, ... up to `stop`

The field in the resonator, in the frame of the tone, with its qubit in `state` (0 or 1). Exact for a wave that is constant over `dt`.
"""
function filling(r::Resonator, state, f_tone, b, shape; stop, dt)
    M, input = motion(r, state == 0 ? r.f0 : r.f1, f_tone)
    P = exp(M * dt)
    g = M \ ((P - I) * input)
    x, out = zeros(ComplexF64, length(input)), zeros(ComplexF64, floor(Int, stop / dt))
    for i in eachindex(out)
        x = P * x .+ g .* (b * height(shape, (i - 0.5) * dt))
        out[i] = x[1]
    end
    return out
end

"""
A resonator as the twin gives it, or as `[field.<resonator>]` says it was measured: `(resonator, f_r, chi, gain)`. `gain`: the power of
the wave that arrives (photons per ns) for each mW at the instrument, from `calibration`; `nothing` without one.
"""
function resonator_of(c, q, r)
    fields = get(c.task, "field", Dict{String,Any}())
    x = check_keys(get(fields, string(r), Dict{String,Any}()), "[field.$r]"; optional = ("f_r", "chi", "kappa", "filter", "calibration"))
    all(v -> v[2] isa Real && !(v[2] isa Bool), filter(v -> !(v[1] in ("filter", "calibration")), collect(x))) || throw(ArgumentError("[field.$r]: f_r, chi and kappa are numbers in GHz"))
    pair = ModelSpec(q => c.spec.reps[q], r => c.spec.reps[r])
    ask(obs, targets) = predict(c.device, obs, targets, c.op, pair)
    f0 = haskey(x, "f_r") ? Float64(x["f_r"]) : ask(:f_r, [r])
    chi = haskey(x, "chi") ? Float64(x["chi"]) : ask(:chi, [q, r])
    f1 = f0 - 2chi
    if haskey(x, "filter")
        haskey(x, "kappa") && throw(ArgumentError("[field.$r]: give kappa or filter: behind a filter the line width follows from it"))
        p = check_keys(x["filter"], "[field.$r] filter"; required = ("freq", "kappa", "j"))
        all(v -> v isa Real && v > 0, values(p)) || throw(ArgumentError("[field.$r] filter: freq, kappa and j must be positive"))
        filter_ = (freq = Float64(p["freq"]), kappa = Float64(p["kappa"]), j = Float64(p["j"]))
        bare0, bare1 = behind_filter(f0, filter_), behind_filter(f1, filter_)
        out = Resonator(bare0, bare1, resonance(bare0, filter_)[2], 0.0, filter_)
    elseif haskey(x, "kappa")
        out = Resonator(f0, f1, Float64(x["kappa"]), 0.0, nothing)
    else
        lost = nominal(c.device, r, :kappa_int)
        out = Resonator(f0, f1, lost + nominal(c.device, r, :kappa_ext), lost, nothing)
    end
    haskey(x, "calibration") || return out, f0, chi, nothing
    k = check_keys(x["calibration"], "[field.$r] calibration"; required = ("photons", "dbm", "tone"))
    all(v -> v isa Real, values(k)) && k["photons"] > 0 || throw(ArgumentError("[field.$r] calibration: photons (positive), dbm and tone are numbers"))
    return out, f0, chi, wave(out, Float64(k["tone"]), Float64(k["photons"]))^2 / 10^(k["dbm"] / 10)
end

const SHAPE_KEYS = ("length", "edge", "ringup", "ringup_ratio", "ringdown", "ringdown_ratio")

function read_shape(x)
    check_keys(x, "[pulse]"; required = ("length",), optional = SHAPE_KEYS[2:end])
    p = Shape(; (Symbol(k) => Float64(v) for (k, v) in x)...)
    p.length > 0 && min(p.edge, p.ringup, p.ringdown) >= 0 || throw(ArgumentError("[pulse] times must not be negative, and length must be positive"))
    p.ringup + p.ringdown + 2p.edge <= p.length || throw(ArgumentError("[pulse] ringup, ringdown and two edges do not fit in $(p.length) ns"))
    return p
end

end # module Readout
