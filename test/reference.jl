# Independent reference formulas: what the package computed with before the digital twin
# (SCQ.jl 712a1b3), kept here in plain linear algebra so that the tests do not check the
# package against itself.
module Reference

using LinearAlgebra, Optim

"""Transmon in the charge basis; its cosine carries a constant, so energies are shifted by Ej."""
function transmon(Ec, Ej, ng, ncut, nlevels = nothing)
    n = Diagonal(Float64.(-ncut:ncut))
    N = 2ncut + 1
    cosphi = 0.5 .* (diagm(1 => ones(N - 1)) + diagm(-1 => ones(N - 1))) - I
    H = 4Ec .* (n - ng * I)^2 - Ej .* cosphi
    nlevels === nothing && return Matrix(H), Matrix(n)
    F = eigen(Symmetric(Matrix(H)))
    U = F.vectors[:, 1:nlevels]
    return diagm(F.values[1:nlevels]), U' * n * U
end

Ej_eff(Ej_max, flux, d) = Ej_max * sqrt(cos(pi * flux)^2 + d^2 * sin(pi * flux)^2)

"""Second-order dispersive shift of level i (1-based), counter-rotating terms included."""
dispersive_shift(E, Q, i, f, g) =
    sum(2 * (E[j] - E[i]) * abs2(g * Q[i, j]) / (f^2 - (E[j] - E[i])^2) for j in eachindex(E))

"""The old Nelder-Mead fit of (Ej, Ec) to f01 and alpha."""
function fit_transmon_params(f01, alpha, ng; ncut = 20)
    Ec0 = -alpha
    function loss(p)
        (p[1] <= 0 || p[2] <= 0) && return Inf
        e = eigvals(Symmetric(transmon(p[2], p[1], ng, ncut)[1]))
        return (e[2] - e[1] - f01)^2 + (e[3] - 2e[2] + e[1] - alpha)^2
    end
    r = optimize(loss, [(f01 - alpha)^2 / (8Ec0), Ec0], NelderMead(),
                 Optim.Options(f_abstol = 1e-15, x_abstol = 1e-15, iterations = 10000))
    return Tuple(Optim.minimizer(r))
end

"""Pulsed field as the old shaped_readout_field computed it (angular rates, sampled)."""
function pulsed_field(delta, kappa, eps, shape, t; Du, first = 0.0, third = 0.0)
    d = -im * delta - kappa / 2
    cal(A, t0, a0) = im * A / d + (a0 - im * A / d) * exp(d * (t - t0))
    at(A, t0, a0, t1) = im * A / d + (a0 - im * A / d) * exp(d * (t1 - t0))
    shape == :square && return t <= Du ? cal(eps, 0, 0) : cal(0, Du, at(eps, 0, 0, Du))
    k = abs(1 / (1 - exp(d * first)))
    kd = -abs(1 / (exp(-d * third) - 1))
    a1 = at(eps * k, 0, 0, first)
    a2 = at(eps, first, a1, Du)
    a3 = at(eps * kd, Du, a2, Du + third)
    t <= first && return cal(eps * k, 0, 0)
    t <= Du && return cal(eps, first, a1)
    t <= Du + third && return cal(eps * kd, Du, a2)
    return cal(0, Du + third, a3)
end

end # module Reference
