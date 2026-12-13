"""
    Floquet

Quasienergies and Floquet modes of `H(t) = H0 + amp cos(2pi f_d t) X`, with
`H0` in rad/ns (as `assemble` gives it) and `amp`, `f_d` in cyclic GHz.

The modes are the eigenvectors of the one-period propagator U(T, 0), so they
hold at whole drive periods, t = m T.
"""
module Floquet

using QuantumToolbox: Qobj, QobjEvo, sesolve, qeye_like
using LinearAlgebra

export FloquetBasis, floquet_modes, floquet_basis, track, hybridization, nearest_slice,
       shirley_quasienergies

"""
    floquet_modes(H0, X, f_d, amp) -> (quasi, modes)

Quasienergies (cyclic GHz, ascending, in (-f_d/2, f_d/2]) and the modes as the
columns of a matrix.
"""
function floquet_modes(H0::AbstractMatrix, X::AbstractMatrix, f_d::Real, amp::Real)
    f_d > 0 || throw(ArgumentError("the drive frequency must be > 0, got $f_d"))
    T = 1 / f_d
    w, A = 2pi * f_d, 2pi * amp
    H = Qobj(Matrix{ComplexF64}(H0))
    Ht = QobjEvo((H, (Qobj(Matrix{ComplexF64}(X)), (p, t) -> A * cos(w * t))))
    U = sesolve(Ht, qeye_like(H), [0, T]; progress_bar = Val(false)).states[end].data
    F = eigen(Matrix(U))
    q = -angle.(F.values) ./ (2pi * T)
    k = sortperm(q)
    modes = F.vectors[:, k]
    for c in eachcol(modes)
        normalize!(c)
    end
    return q[k], modes
end

"""
    FloquetBasis

`amps` (GHz), `quasi[i, j]` (GHz) and `modes[i, j, :]`: mode `j` at `amps[i]`.
"""
struct FloquetBasis
    f_d::Float64
    amps::Vector{Float64}
    quasi::Matrix{Float64}
    modes::Array{ComplexF64,3}
end

"""`floquet_basis(H0, X, f_d, amps)`: the modes at every amplitude, on all threads."""
function floquet_basis(H0::AbstractMatrix, X::AbstractMatrix, f_d::Real, amps::AbstractVector)
    n, m = length(amps), size(H0, 1)
    quasi, modes = zeros(n, m), zeros(ComplexF64, n, m, m)
    solve(i) = begin
        q, v = floquet_modes(H0, X, f_d, amps[i])
        quasi[i, :] .= q
        modes[i, :, :] .= transpose(v)
    end
    if Threads.nthreads() > 1 && n > 1
        blas = BLAS.get_num_threads()          # one BLAS thread each, or they compete
        BLAS.set_num_threads(1)
        try
            Threads.@threads for i in 1:n
                solve(i)
            end
        finally
            BLAS.set_num_threads(blas)
        end
    else
        foreach(solve, 1:n)
    end
    return FloquetBasis(f_d, collect(Float64, amps), quasi, modes)
end

_best(ref, modes) = argmax([abs2(dot(ref, m)) for m in eachrow(modes)])

const REFERENCES = ("bare", "adiabatic")

"""
    track(basis, states; reference) -> labels

`labels[i, k]`: which mode at `amps[i]` belongs to the undriven state
`states[:, k]` (columns). `"bare"` compares every amplitude with the undriven
state itself; `"adiabatic"` with the mode found at the previous amplitude.
"""
function track(b::FloquetBasis, states::AbstractMatrix; reference::AbstractString)
    reference in REFERENCES || throw(ArgumentError(
        "reference must be one of $(join(REFERENCES, ", ")), got $(repr(reference))"))
    labels = zeros(Int, length(b.amps), size(states, 2))
    for k in axes(states, 2)
        ref = Vector{ComplexF64}(states[:, k])
        for i in eachindex(b.amps)
            labels[i, k] = _best(ref, @view b.modes[i, :, :])
            reference == "adiabatic" && (ref = b.modes[i, labels[i, k], :])
        end
    end
    return labels
end

"""
    hybridization(basis, states, labels; reference) -> Theta

`Theta[i, k] = 1 - |<ref|mode>|^2` of the tracked mode (arXiv:2501.09161,
Eq. S30), with the reference state of `track`.
"""
function hybridization(b::FloquetBasis, states::AbstractMatrix, labels::AbstractMatrix{Int};
                       reference::AbstractString)
    out = zeros(size(labels))
    for k in axes(labels, 2), i in axes(labels, 1)
        ref = reference == "bare" || i == 1 ? states[:, k] : b.modes[i-1, labels[i-1, k], :]
        out[i, k] = 1 - abs2(dot(ref, b.modes[i, labels[i, k], :]))
    end
    return out
end

"""The index of the amplitude on the grid that is nearest to `amp`."""
nearest_slice(amps, amp) = argmin(abs.(amps .- amp))

"""
    shirley_quasienergies(H0, X, f_d, amp; replicas = 10) -> all eigenvalues (GHz)

The extended-space (Shirley) Hamiltonian, as an independent check of
`floquet_modes`: every quasienergy appears there modulo `f_d`.
"""
function shirley_quasienergies(H0::AbstractMatrix, X::AbstractMatrix, f_d::Real, amp::Real;
                               replicas::Int = 10)
    m = -replicas:replicas
    N, n = length(m), size(H0, 1)
    shift = diagm(1 => ones(N - 1), -1 => ones(N - 1))
    K = kron(Matrix(I, N, N), H0 ./ 2pi) + kron(Diagonal(m .* f_d), Matrix(I, n, n)) +
        kron(shift, X .* (amp / 2))
    return eigvals(Hermitian(Matrix{ComplexF64}(K)))
end

end # module Floquet
