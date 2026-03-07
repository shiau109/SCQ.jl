module Resonator
    using QuantumToolbox, LinearAlgebra, SparseArrays

    # Define the physical reality of the Resonator
    Base.@kwdef struct ResonatorPhyParams
        omega_r::Float64 = 6.0       # Resonator frequency (GHz)
        kappa_c::Float64 = 0.0       # Damping rate (GHz)
        g::Float64       = 0.0       # Qubit–resonator coupling (GHz)
    end

    # Define the physical reality of the Driving Field
    Base.@kwdef struct DrivingPhyParams
        omega_d::Float64 = 6.0       # Driving frequency (GHz)
        amplitude::Float64 = 0.0     # Driving amplitude
    end


    """
        amp_func(res_phys, drive_phys, t)

    Amplitude function with exponential ramp-up.
    """
    function amp_func(res_phys::ResonatorPhyParams, drive_phys::DrivingPhyParams, t::Float64)     
        return drive_phys.amplitude * (1 - exp(-res_phys.kappa_c * t / 2.0)) 
    end

    """
        coherent_resonator_field(res_phys, drive_phys, a_0, t)

    Calculate coherent resonator field evolution.
    """
    function coherent_resonator_field(res_phys::ResonatorPhyParams, drive_phys::DrivingPhyParams, a_0::Number, t::Float64)
        Delta = res_phys.omega_r - drive_phys.omega_d
        Gamma = (res_phys.kappa_c / 2.0) + (im * Delta)
        alpha_ss = (-im * drive_phys.amplitude) / Gamma
        return alpha_ss + (a_0 - alpha_ss) * exp(-Gamma * t)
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
    function resonator_drive_amp_to_photon(res_phys::ResonatorPhyParams, drive_phys::DrivingPhyParams)
        return (2.0 * drive_phys.amplitude / res_phys.kappa_c)^2
    end

end # module Resonator