module TransmonResonator
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export TransmonResonatorPhyParams
    export photon_to_charge_drive_amp, charge_drive_amp_to_photon
    export dispersive_term, dispersive_shift

    # Composite component: parameters describing the link between a transmon
    # and a resonator. `g` is the transverse coupling strength; `X_eff` is the
    # effective dispersive shift χ used by readout routines to obtain
    # conditional |g⟩/|e⟩ responses by shifting the drive frequency by ∓X_eff.
    Base.@kwdef struct TransmonResonatorPhyParams
        g::Float64     = 6.0   # Transverse coupling strength (GHz)
        X_eff::Float64 = 0.0   # Effective dispersive shift χ (GHz)
    end

    """
        photon_to_charge_drive_amp(n_photon, g)

    Convert intracavity photon number `n_photon` to the equivalent transmon
    charge-line drive amplitude `A_q = 2 g sqrt(n_photon)` (GHz).
    """
    photon_to_charge_drive_amp(n_photon::Real, g::Real) = 2 * g * sqrt(n_photon)

    """
        charge_drive_amp_to_photon(A_q, g)

    Inverse of `photon_to_charge_drive_amp`: `n_photon = (A_q / (2 g))^2`.
    """
    charge_drive_amp_to_photon(A_q::Real, g::Real) = (A_q / (2 * g))^2

    """
        dispersive_term(λ, n_charge, i, j, omega, g)

    Single-pair dispersive coupling contribution

        2 ω_ij |g · n_charge[i, j]|^2 / (omega^2 - ω_ij^2),    ω_ij = λ[j] - λ[i].
    """
    function dispersive_term(λ, n_charge, i::Int, j::Int, omega::Real, g::Real)
        ω_ij = λ[j] - λ[i]
        return 2 * ω_ij * abs2(g * n_charge[i, j]) / (omega^2 - ω_ij^2)
    end

    """
        dispersive_shift(λ, n_charge, i, omega, g)

    Sum `dispersive_term(λ, n_charge, i, j, omega, g)` over all `j`.
    The diagonal `j == i` term vanishes (`ω_ii = 0`), so it is included
    harmlessly.
    """
    function dispersive_shift(λ, n_charge, i::Int, omega::Real, g::Real)
        return sum(dispersive_term(λ, n_charge, i, j, omega, g) for j in 1:length(λ))
    end

end # module TransmonResonator
