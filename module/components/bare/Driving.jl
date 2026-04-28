module Driving
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export DrivingPhyParams, PulseShapeParams

    # Define the physical reality of the Driving Field
    Base.@kwdef struct DrivingPhyParams
        omega_d::Float64 = 6.0       # Driving frequency (GHz)
        amplitude::Float64 = 0.0     # Driving amplitude (direct cavity-drive ε)
    end

    """
        PulseShapeParams(; pulse_shape, phase_correction, time, ti, Du,
                          first_step_Du, third_step_Du, samples_per_ns)

    Pulse-shaping parameters for piecewise-constant readout / drive envelopes.

    # Fields
    - `pulse_shape`      : `:Square`, `:TwoStep`, or `:ThreeStep`. Default `:Square`.
                           Strings are auto-converted to `Symbol` (TOML-friendly).
    - `phase_correction` : if `true`, keep complex correction factor; otherwise use
                           its modulus (amplitude-only correction). Default `false`.
    - `time`             : total simulation time (ns).
    - `ti`               : pulse start time (ns). Default `0.0`.
    - `Du`               : pulse end time (ns) for Square/TwoStep, or main-step
                           end time (ns) for ThreeStep.
    - `first_step_Du`    : duration of first correction step (ns). Default `0.0`.
    - `third_step_Du`    : duration of trailing correction step, ThreeStep only (ns).
                           Default `0.0`.
    - `samples_per_ns`   : time-grid resolution (points per ns). Default `10`.
    """
    struct PulseShapeParams
        pulse_shape::Symbol
        phase_correction::Bool
        time::Float64
        ti::Float64
        Du::Float64
        first_step_Du::Float64
        third_step_Du::Float64
        samples_per_ns::Int
    end

    function PulseShapeParams(;
        pulse_shape = :Square,
        phase_correction::Bool = false,
        time::Real = 0.0,
        ti::Real = 0.0,
        Du::Real = 0.0,
        first_step_Du::Real = 0.0,
        third_step_Du::Real = 0.0,
        samples_per_ns::Integer = 10,
    )
        return PulseShapeParams(
            Symbol(pulse_shape),
            phase_correction,
            Float64(time),
            Float64(ti),
            Float64(Du),
            Float64(first_step_Du),
            Float64(third_step_Du),
            Int(samples_per_ns),
        )
    end

end # module Driving