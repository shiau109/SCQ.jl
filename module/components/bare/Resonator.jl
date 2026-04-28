module Resonator
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export ResonatorPhyParams
    export amp_func
    export photon_to_resonator_drive_amp, resonator_drive_amp_to_photon

    # Define the physical reality of the Resonator
    Base.@kwdef struct ResonatorPhyParams
        omega::Float64 = 6.0         # Resonator frequency (GHz)
        kappa_c::Float64 = 0.0       # External coupling rate (GHz)
        kappa_i::Float64 = 0.0       # Internal loss rate (GHz)
    end


    """
        amp_func(res_phys, drive_phys, t)

    Amplitude function with exponential ramp-up.
    """
    function amp_func(res_phys::ResonatorPhyParams, drive_phys, t::Float64)
        return drive_phys.amplitude * (1 - exp(-res_phys.kappa_c * t / 2.0))
    end

    """
        photon_to_resonator_drive_amp(n_photon, res_phys)

    Convert target photon number to required drive amplitude.
    """
    function photon_to_resonator_drive_amp(n_photon::Real, res_phys::ResonatorPhyParams)
        return sqrt(n_photon) * res_phys.kappa_c / 2.0
    end

    """
        resonator_drive_amp_to_photon(res_phys, drive_phys)

    Convert applied drive amplitude to steady-state photon number.
    """
    function resonator_drive_amp_to_photon(res_phys::ResonatorPhyParams, drive_phys)
        return (2.0 * drive_phys.amplitude / res_phys.kappa_c)^2
    end

end # module Resonator
