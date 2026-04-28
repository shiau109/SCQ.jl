module TransmonResonator
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export TransmonResonatorPhyParams

    # Composite component: parameters describing the link between a transmon
    # and a resonator. Currently a thin wrapper around the coupling strength,
    # but lives in `composite/` because it conceptually depends on a transmon
    # and a resonator existing.
    Base.@kwdef struct TransmonResonatorPhyParams
        g::Float64     = 6.0   # Transverse coupling strength (GHz)
        X_eff::Float64 = 0.0   # Effective dispersive shift χ (GHz); used by
                               # readout routines to obtain conditional
                               # |g⟩/|e⟩ responses by shifting the drive
                               # frequency by ∓X_eff.
    end

end # module TransmonResonator