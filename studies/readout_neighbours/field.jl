# What the field that a readout tone leaves in a resonator does to the qubit of that resonator. Included by workflow.jl. The
# resonator, its filter and the pulse are SCQ.Readout's.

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
