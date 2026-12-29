# What a gate on one qubit does to another one that its drive also reaches. Included by workflow.jl.

"""
A calibrated single-qubit pulse of `source`: a raised cosine of `length` ns that turns the source by `angle` (rad) at
its own f01, with a quadrature of `drag` times 1/alpha (1 = full first-order DRAG; the pulse then has no weight one
anharmonicity below its drive, and more above it).
"""
struct Pulse
    length::Float64
    drag::Float64
end

"""Rabi rate (GHz) of the two quadratures of a pulse of `angle` at time `t`; `alpha`: the source's anharmonicity (GHz)."""
function rabi(p::Pulse, angle, alpha, t)
    x = 2pi * t / p.length
    peak = angle / (pi * p.length)                       # 2 pi times the area under peak (1 - cos x) / 2 is `angle`
    return peak * (1 - cos(x)) / 2, -p.drag / alpha * peak * sin(x) / (2 * p.length)
end

"""
    kick(E, up, own, ratio, p, fd, alpha; angles, phase, dt) -> U

A qubit (levels `E` in GHz with E[1] = 0, ladder elements `up[n] = |<n|Q|n+1>| / |<0|Q|1>|`) while it plays its own
pulse `own` and feels `ratio` times the Rabi rate of another qubit's pulse `p`, driven at `fd`; `alpha` is the other
qubit's. `angles`: of its own pulse and of the other's (rad); `phase`: of the other drive against its own at the start
(rad). All levels, in the frame of its own f01, no approximation in either strength.

The own pulse matters: while it plays, the qubit's splitting in that frame is its Rabi rate, tens of MHz, and a
neighbour's drive tens of MHz away then finds it much nearer.
"""
function kick(E, up, own::Pulse, ratio, p::Pulse, fd, alpha; angles = (pi, pi), phase = 0.0, dt = 0.5)
    n, f, a_own = length(E), E[2], E[3] - 2E[2]
    n_t = ceil(Int, max(own.length, p.length) / dt)
    h = max(own.length, p.length) / n_t
    U, H, psi = Matrix{ComplexF64}(I, n, n), zeros(ComplexF64, n, n), zeros(ComplexF64, n, n)
    for i in 1:n_t
        t = (i - 0.5) * h
        a, b = t < own.length ? rabi(own, angles[1], a_own, t) : (0.0, 0.0)
        c, d = t < p.length && ratio != 0 ? rabi(p, angles[2], alpha, t) : (0.0, 0.0)
        w = a - im * b + ratio * (c - im * d) * cis(2pi * (fd - f) * t + phase)
        for k in 1:n
            H[k, k] = -2pi * im * h * (E[k] - (k - 1) * f)
            k < n || continue
            H[k, k+1] = -2pi * im * h * up[k] * w / 2
            H[k+1, k] = -conj(H[k, k+1])
        end
        # exp(H) U by its series, in place: the step is a small fraction of every period
        psi .= U
        for m in 1:15
            mul!(psi, H, copy(psi), 1 / m, 0)
            U .+= psi
        end
    end
    return U
end

"""Average gate error of `U` against `U0` on the lowest two levels, and the population that leaves them."""
function lost(U, U0)
    M = (U0'*U)[1:2, 1:2]
    return (error = 1 - (abs2(tr(M)) + real(tr(M * M'))) / 6, leak = 1 - real(tr(M * M')) / 2)
end

"""
    disturbance(E, up, own, ratio, p, fd, alpha; pi_share, phases) -> (; error, leak)

The extra error of one pulse of a qubit because the other one plays at the same time, averaged as in a random
circuit: either pulse is a pi with probability `pi_share`, else a pi/2, and the two drives, which are at
different frequencies, meet at every phase.
"""
function disturbance(E, up, own::Pulse, ratio, p::Pulse, fd, alpha; pi_share = 8 / 44, phases = 6, dt = 0.5)
    error = leak = 0.0
    ratio == 0 && return (; error, leak)
    kinds = ((pi, pi_share), (pi / 2, 1 - pi_share))
    for (a, wa) in kinds
        U0 = kick(E, up, own, 0.0, p, fd, alpha; angles = (a, 0.0), dt)
        for (b, wb) in kinds, k in 1:phases
            x = lost(kick(E, up, own, ratio, p, fd, alpha; angles = (a, b), phase = 2pi * k / phases, dt), U0)
            error += wa * wb * x.error / phases
            leak += wa * wb * x.leak / phases
        end
    end
    return (; error, leak)
end
