module Resonator
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export ResonatorPhyParams

    # Define the physical reality of the bare Resonator. The internal loss
    # rate `kappa_i` is an intrinsic property of the resonator itself, while
    # the external coupling rate `kappa_c` belongs to the resonator-environment
    # interaction and lives on `ResonatorWaveguidePhyParams`
    # (composite/ResonatorWaveguide.jl).
    Base.@kwdef struct ResonatorPhyParams
        omega::Float64 = 6.0         # Resonator frequency (GHz)
        kappa_i::Float64 = 0.0       # Internal loss rate (GHz)
    end

end # module Resonator
