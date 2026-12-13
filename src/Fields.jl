"""
    Fields

Classical field of a driven, lossy resonator, in closed form. All frequencies
are cyclic GHz, times ns. With `delta = f_r - f_d`, `kappa` the FWHM and `eps`
the drive rate (Omega/2pi on the resonator's drive line):

    da/dt = -(2pi) [ i delta a + (kappa/2) a + i eps v(t) ]

`v(t)` is the pulse envelope. Every function returns `alpha(t)` as a callable
that is exact at any time, so nothing depends on a sampling grid.
"""
module Fields

export Pulse, constant_field, pulsed_field, square_photons, steady_photons, field_edges

"""
    Pulse(shape; ti = 0, Du, first = 0, third = 0, phase_correction = false)

A readout pulse from `ti` to `ti + Du` (ns).

- `:square`: constant;
- `:two_step`: a stronger first step of length `first` that brings the field to
  its steady state at once;
- `:three_step`: also a reversed last step of length `third`, after `ti + Du`,
  that empties the resonator.

The step heights follow from the detuning and kappa. Without
`phase_correction` only their modulus is applied.
"""
struct Pulse
    shape::Symbol
    ti::Float64
    Du::Float64
    first::Float64
    third::Float64
    phase_correction::Bool
end

function Pulse(shape; ti::Real = 0.0, Du::Real, first::Real = 0.0, third::Real = 0.0,
               phase_correction::Bool = false)
    s = Symbol(shape)
    s in (:square, :two_step, :three_step) || throw(ArgumentError(
        "pulse shape must be square, two_step or three_step, got $shape"))
    Du > 0 && ti >= 0 || throw(ArgumentError("a pulse needs Du > 0 and ti >= 0"))
    s == :square || 0 < first < Du || throw(ArgumentError("$s needs 0 < first < Du"))
    s != :three_step || third > 0 || throw(ArgumentError("three_step needs third > 0"))
    s == :square && first != 0 && throw(ArgumentError("a square pulse has no `first` step"))
    s != :three_step && third != 0 && throw(ArgumentError("only three_step has a `third` step"))
    return Pulse(s, ti, Du, first, third, phase_correction)
end

_rate(delta, kappa) = 2pi * (im * delta + kappa / 2)

"""The photon number a constant drive settles at."""
steady_photons(delta, kappa, eps) = abs2(2pi * eps / _rate(delta, kappa))

"""`constant_field(delta, kappa, eps; a0 = 0)`: the drive is on from t = 0."""
function constant_field(delta, kappa, eps; a0::Number = 0.0)
    G = _rate(delta, kappa)
    ss = -im * 2pi * eps / G
    return t -> ss + (a0 - ss) * exp(-G * t)
end

"""The pulse envelope as steps `(t_start, v)`; the last one is 0."""
function envelope(delta, kappa, p::Pulse)
    G = _rate(delta, kappa)
    fix(z) = p.phase_correction ? complex(z) : complex(abs(z))
    stop = p.ti + p.Du
    p.shape == :square && return [(p.ti, 1.0 + 0im), (stop, 0.0im)]
    up = fix(1 / (1 - exp(-G * p.first)))
    p.shape == :two_step && return [(p.ti, up), (p.ti + p.first, 1.0 + 0im), (stop, 0.0im)]
    down = -fix(1 / (exp(G * p.third) - 1))
    return [(p.ti, up), (p.ti + p.first, 1.0 + 0im), (stop, down), (stop + p.third, 0.0im)]
end

"""
    pulsed_field(delta, kappa, eps, pulse) -> (alpha, v)

The field `alpha(t)` and the envelope `v(t)` of a pulsed drive, both callable.
"""
function pulsed_field(delta, kappa, eps, p::Pulse)
    G = _rate(delta, kappa)
    steps = envelope(delta, kappa, p)
    t0 = first.(steps)
    ss = [-im * 2pi * eps * v / G for (_, v) in steps]
    a0 = zeros(ComplexF64, length(steps))
    for k in 2:length(steps)
        a0[k] = ss[k-1] + (a0[k-1] - ss[k-1]) * exp(-G * (t0[k] - t0[k-1]))
    end
    function alpha(t)
        k = searchsortedlast(t0, t)
        k == 0 && return 0.0im
        return ss[k] + (a0[k] - ss[k]) * exp(-G * (t - t0[k]))
    end
    v(t) = (k = searchsortedlast(t0, t); k == 0 ? 0.0im : steps[k][2])
    return alpha, v
end

"""The times where a pulse jumps."""
field_edges(p::Pulse) = p.shape == :square ? [p.ti, p.ti + p.Du] :
    p.shape == :two_step ? [p.ti, p.ti + p.first, p.ti + p.Du] :
    [p.ti, p.ti + p.first, p.ti + p.Du, p.ti + p.Du + p.third]

"""
    square_photons(n; ti = 0, Du, rise = 0) -> (alpha, edges)

A given photon number instead of a drive: `n(t)` ramps linearly 0 -> `n` over
`[ti, ti + rise]`, stays, and ramps back over `[ti + Du, ti + Du + rise]`.
`alpha = sqrt(n(t))` is real. `edges` are the times of its jumps and kinks.
"""
function square_photons(n::Real; ti::Real = 0.0, Du::Real, rise::Real = 0.0)
    n >= 0 || throw(ArgumentError("the photon number must be >= 0, got $n"))
    0 <= rise <= Du || throw(ArgumentError("need 0 <= rise <= Du, got rise = $rise, Du = $Du"))
    t1 = ti + Du
    function level(t)
        t < ti && return 0.0
        t < ti + rise && return (t - ti) / rise
        t < t1 && return 1.0
        t < t1 + rise && return 1 - (t - t1) / rise
        return 0.0
    end
    return (t -> sqrt(n * level(t))), unique([ti, ti + rise, t1, t1 + rise] .* 1.0)
end

end # module Fields
