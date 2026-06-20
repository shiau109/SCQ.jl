module ExchangeCoupling
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export ExchangeCouplingPhyParams
    export exchange_coupling_op

    # Composite component: a transverse / XY (exchange) coupling between two
    # systems. `g` is the exchange strength. The interaction is
    #   H_int = g (sigma+_1 sigma-_2 + sigma-_1 sigma+_2)
    #         = (g/2) (X_1 X_2 + Y_1 Y_2)                        (2-level form)
    #         = g (a_1' a_2 + a_1 a_2')                          (ladder form, RWA)
    # It is the RWA + level-truncation limit of the capacitive coupling
    # J n_1 n_2, but a genuinely different operator (capacitive keeps the
    # counter-rotating a_1' a_2' + a_1 a_2 terms). Works unchanged for a
    # multilevel transmon (`a`) or a 2-level qubit (`sigma-`).
    Base.@kwdef struct ExchangeCouplingPhyParams
        g::Float64 = 0.0   # Exchange / transverse coupling strength (GHz)
    end

    """
        exchange_coupling_op(op1, op2)

    Exchange (transverse / XY) interaction operator `op1' op2 + op1 op2'`. The
    two operators must live in the same joint Hilbert space (the caller embeds
    them, e.g. `tensor(a1, I2)` and `tensor(I1, a2)`); `op1`, `op2` are the
    lowering operators of the two coupled systems (`a` for a ladder mode,
    `sigma-` for a qubit). Multiply by `g` for the full `H_int`.
    """
    exchange_coupling_op(op1, op2) = Qobj(op1' * op2 + op1 * op2')

end # module ExchangeCoupling
