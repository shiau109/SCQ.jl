module Coupling
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export CouplingPhyParams

    # Define the physical reality of the Coupling
    Base.@kwdef struct CouplingPhyParams
        g::Float64 = 6.0       # Coupling strength (GHz)
    end



end # module Coupling