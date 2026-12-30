# Random two-qubit Clifford circuits over a CZ and single-qubit pulses, as SCQO's `pair_rb` plays them: the same
# gate set, the same shortest decompositions, the same way of putting pulses side by side. Included by workflow.jl.

"""
The six pulses of one member: x90, -x90, y90, -y90, x180, y180. A LAYER is `(a, b)`: pulse `a` on the moving member and
`b` on the other one at once, 0 = none; `CZ` is the gate. States are ordered |moving other>: 00, 01, 10, 11.
"""
const PULSES = let r(x, y, a) = ComplexF64[cos(a/2) (-1im*x-y)*sin(a/2); (-1im*x+y)*sin(a/2) cos(a/2)]
    [r(1, 0, pi / 2), r(1, 0, -pi / 2), r(0, 1, pi / 2), r(0, 1, -pi / 2), r(1, 0, pi), r(0, 1, pi)]
end
const CZ = (-1, -1)
const LAYER = Tuple{Int,Int}
const NONE = ComplexF64[1 0; 0 1]

pulse_of(a) = a == 0 ? NONE : PULSES[a]
unitary(l::LAYER) = l == CZ ? ComplexF64[1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 -1] : kron(pulse_of(l[1]), pulse_of(l[2]))

"""A Clifford without its global phase: its entries are 0 or of size 1, 1/sqrt(2) or 1/2, so four times them round apart."""
function key_of(U)
    i = findfirst(x -> abs(x) > 1e-6, vec(U))
    f = conj(U[i]) / abs(U[i])
    return ntuple(n -> (x = 4 * f * U[(n+1)÷2]; round(Int8, isodd(n) ? real(x) : imag(x))), 32)
end

"""Pulses on different members that follow each other share a layer; a gate has its own."""
function side_by_side(tokens)
    out, a, b = LAYER[], 0, 0
    flush() = ((a, b) == (0, 0) || push!(out, (a, b)); a = b = 0)
    for (who, p) in tokens
        who == 0 && (flush(); push!(out, CZ); continue)
        (who == 1 ? a : b) == 0 || flush()
        who == 1 ? (a = p) : (b = p)
    end
    flush()
    return out
end

"""
    cliffords() -> (; layers, unitaries, index)

The 11520 elements, each with the layers of a decomposition that has the fewest gates and then the fewest pulses.
"""
function cliffords()
    moves = [[((1, p), kron(PULSES[p], NONE), 1) for p in 1:6]; [((2, p), kron(NONE, PULSES[p]), 1) for p in 1:6]; [((0, 0), unitary(CZ), 10)]]
    one_ = Matrix{ComplexF64}(I, 4, 4)
    best = Dict(key_of(one_) => (0, Tuple{Int,Int}[], one_))
    queue = Dict(0 => [key_of(one_)])                      # by cost, first in first out
    done, layers, unitaries = Dict{NTuple{32,Int8},Int}(), Vector{LAYER}[], Matrix{ComplexF64}[]
    cost = 0
    while !isempty(queue)
        for key in pop!(queue, cost, [])
            haskey(done, key) && continue
            c, tokens, U = best[key]
            push!(layers, side_by_side(tokens))
            push!(unitaries, U)
            done[key] = length(layers)
            for (token, G, w) in moves
                V = G * U
                new = key_of(V)
                (haskey(done, new) || (haskey(best, new) && best[new][1] <= c + w)) && continue
                best[new] = (c + w, [tokens; token], V)
                push!(get!(queue, c + w, []), new)
            end
        end
        cost += 1
    end
    return (; layers, unitaries, index = done)
end
const GROUP = Ref{Any}(nothing)
function group()
    GROUP[] === nothing && (GROUP[] = cliffords())
    return GROUP[]
end

"""
Numbers that look random and are the same on every computer and in every version of Julia: splitmix64. `u(n)` is a
whole number from 1 to n, `u()` one of a normal distribution.
"""
mutable struct Dice
    state::UInt64
end
function (d::Dice)(n::Integer)
    d.state += 0x9e3779b97f4a7c15
    z = d.state
    z = xor(z, z >> 30) * 0xbf58476d1ce4e5b9
    z = xor(z, z >> 27) * 0x94d049bb133111eb
    return Int(xor(z, z >> 31) % UInt64(n)) + 1
end
(d::Dice)() = sqrt(-2log(d(2^53) / 2.0^53)) * cospi(2 * d(2^53) / 2.0^53)

"""`n` random sequences; for each, the layers of the circuit of every depth, which returns to |00>."""
function random_circuits(depths, n; seed = 1)
    g, dice = group(), Dice(UInt64(seed))
    return map(1:n) do _
        body, U, out = LAYER[], Matrix{ComplexF64}(I, 4, 4), Vector{LAYER}[]
        for m in 1:maximum(depths)
            i = dice(length(g.layers))
            U = g.unitaries[i] * U
            append!(body, g.layers[i])
            m in depths && push!(out, [body; g.layers[g.index[key_of(Matrix(U'))]]])
        end
        out
    end
end
