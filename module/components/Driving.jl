module Driving
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export DrivingPhyParams

    # Define the physical reality of the Driving Field
    Base.@kwdef struct DrivingPhyParams
        omega_d::Float64 = 6.0       # Driving frequency (GHz)
        amplitude::Float64 = 0.0     # Driving amplitude
    end



end # module Driving