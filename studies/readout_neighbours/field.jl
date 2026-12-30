# The field that one readout tone leaves in any resonator of its feedline, and what that field does to the qubit of
# that resonator. Included by workflow.jl. Frequencies in GHz, times in ns, line widths as full widths.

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
    disturb(r, f_tone, b, shape; stop, flips = (), dt = 0.1) -> (; coherence, peak, left, apart)

What the pulse does to the qubit of `r` until `stop`. The qubit is in a superposition; its two states see the fields a_0 and a_1, and
its coherence follows `dc/dt = -2 pi i (f0 - f1) a_0 a_1* c`, exact for a linear resonator. `flips`: times of x180 pulses on that qubit, after
each of which the states have changed places. `coherence` is complex: its angle is the phase the qubit has turned, its size what is
left. `peak` and `left`: the most photons, and those at `stop`, with the qubit in 0; `apart`: the integral of |a_0 - a_1|^2 (ns).
"""
function disturb(r::Resonator, f_tone, b, shape; stop, flips = (), dt = 0.1)
    n = max(ceil(Int, stop / dt), 1)
    h = stop / n
    steps = map((r.f0, r.f1)) do f
        M, input = motion(r, f, f_tone)
        P = exp(M * h)
        (P, M \ ((P - I) * input))
    end
    x = [zeros(ComplexF64, size(steps[1][1], 1)) for _ in 1:2]              # of the branch that began in 0, and in 1
    turned, s, product, apart, peak, k = 0.0im, 1, 0.0im, 0.0, 0.0, 1
    times = sort!(collect(Float64, flips))
    for i in 1:n
        t = (i - 0.5) * h
        if k <= length(times) && t >= times[k]
            s, k = -s, k + 1
        end
        v = b * height(shape, t)
        before = product
        for j in 1:2
            P, g = steps[(s == 1) == (j == 1) ? 1 : 2]
            x[j] = P * x[j] .+ g .* v
        end
        product = x[1][1] * conj(x[2][1])
        turned += -2pi * im * s * (r.f0 - r.f1) * (before + product) / 2 * h
        apart += abs2(x[1][1] - x[2][1]) * h
        peak = max(peak, abs2(x[s == 1 ? 1 : 2][1]))
    end
    return (; coherence = exp(turned), peak, left = abs2(x[s == 1 ? 1 : 2][1]), apart)
end

"""The chance that the phase of the qubit has flipped: (1 - what is left of its coherence) / 2."""
flipped(d) = (1 - abs(d.coherence)) / 2
