module Qubit
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export QubitPhyParams

    # A two-level ("dim = 2") system: resonator-like, but truncated to 2 levels.
    # `omega` is the qubit frequency; `gamma` is the T1 (energy-relaxation) loss
    # rate. dim is NOT stored here -- a qubit is definitionally 2-level, so
    # consumers always build it at dim 2 (see coupled_network/switched_transfer).
    Base.@kwdef struct QubitPhyParams
        omega::Float64 = 5.0         # Qubit frequency (GHz)
        gamma::Float64 = 0.0         # T1 (energy-relaxation) loss rate (GHz)
    end

end # module Qubit
