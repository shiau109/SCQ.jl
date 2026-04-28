module ResonatorWaveguide
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export coherent_resonator_field, shaped_readout_field

    """
        coherent_resonator_field(res_phys, drive_phys, t, a_0=0.0)

    Closed-form intracavity coherent-state amplitude alpha(t) for a driven, lossy
    resonator under the SCQ.jl direct-drive convention
    `da/dt = -i Delta a - (kappa_c/2) a - i epsilon`,
    where `Delta = omega_r - omega_d` and `epsilon = drive_phys.amplitude`. Returns
    the complex field alpha at time `t`, given initial value `a_0` at `t = 0`.
    """
    function coherent_resonator_field(res_phys, drive_phys, t::Real, a_0::Number=0.0)
        Delta = res_phys.omega - drive_phys.omega_d
        Gamma = (res_phys.kappa_c / 2.0) + (im * Delta)
        alpha_ss = (-im * drive_phys.amplitude) / Gamma
        return alpha_ss + (a_0 - alpha_ss) * exp(-Gamma * t)
    end

    """
        shaped_readout_field(res_phys, drive_phys, pulse)

    Analytic intracavity-photon evolution for square / two-step / three-step
    readout pulses with optional amplitude & phase correction.

    The single trajectory alpha(t) is computed for the detuning
    Delta = res_phys.omega - drive_phys.omega_d under the SCQ.jl direct-drive
    convention da/dt = -i Delta a - (kappa_eff/2) a - i epsilon, with
    kappa_eff = kappa_c + kappa_i and epsilon = drive_phys.amplitude. To obtain
    conditional |g>/|e> responses in a dispersive setup, call this function
    twice with `omega_d` shifted by +/- chi (i.e. construct two
    `DrivingPhyParams` with different `omega_d`).

    !!! note "Drive convention"
        Matches `coherent_resonator_field`: `drive_phys.amplitude` is the direct
        cavity-drive coefficient epsilon in GHz, not the input-output field a_in.
        With `pulse.pulse_shape = :Square`, the returned `n` reproduces
        |coherent_resonator_field(...)|^2 exactly.

    # Arguments
    - `res_phys`   : `ResonatorPhyParams` (uses `omega`, `kappa_c`, `kappa_i`).
    - `drive_phys` : `DrivingPhyParams` (uses `omega_d`, `amplitude`).
    - `pulse`      : `PulseShapeParams` (pulse shape + timing).

    # Returns
    `NamedTuple` with fields:
      `t`              - time grid (ns)
      `a`              - complex intracavity field alpha(t)
      `n`              - intracavity photon number <n>(t) = |alpha|^2
      `pulse_timeamp`  - complex pulse-shape envelope (correction factor) on
                         each interval
      `ti`, `tf`       - pulse start / end (ns)
    """
    function shaped_readout_field(res_phys, drive_phys, pulse)
        ke    = res_phys.kappa_c
        ki    = res_phys.kappa_i
        keff  = ke + ki
        Delta = res_phys.omega - drive_phys.omega_d
        amp   = drive_phys.amplitude

        pulse_shape      = pulse.pulse_shape
        phase_correction = pulse.phase_correction
        time             = pulse.time
        ti               = pulse.ti
        Du               = pulse.Du
        first_step_Du    = pulse.first_step_Du
        third_step_Du    = pulse.third_step_Du
        samples_per_ns   = pulse.samples_per_ns

        d = -im * Delta - keff / 2

        N = samples_per_ns * Int(round(time)) + 1
        t = collect(range(0.0, stop=float(time), length=N))

        a = zeros(ComplexF64, N)
        pulse_amp = zeros(ComplexF64, N)

        cal(A, t_s, a0, tv) =
            im * A / d + (a0 - im * A / d) * exp(d * (tv - t_s))

        local tf::Float64

        if pulse_shape == :Square
            m1 = (t .>= ti) .& (t .<= ti + Du)
            m2 = t .> ti + Du
            a[m1] .= cal.(amp, ti, 0, t[m1])
            a0_off = cal(amp, ti, 0, ti + Du)
            a[m2] .= cal.(0, ti + Du, a0_off, t[m2])
            pulse_amp[m1] .= 1
            tf = ti + Du

        elseif pulse_shape == :TwoStep
            if phase_correction
                k = 1 / (1 - exp(d * first_step_Du))
            else
                k = abs(1 / (1 - exp(d * first_step_Du)))
            end

            t1 = ti + first_step_Du
            t2 = Du
            m1 = (t .>= ti) .& (t .<= t1)
            m2 = (t .> t1)  .& (t .<= t2)
            m3 = t .> t2

            a[m1] .= cal.(amp * k, ti, 0, t[m1])
            a1 = cal(amp * k, ti, 0, t1)

            a[m2] .= cal.(amp, t1, a1, t[m2])
            a2 = cal(amp, t1, a1, t2)

            a[m3] .= cal.(0, t2, a2, t[m3])

            pulse_amp[m1] .= k; pulse_amp[m2] .= 1
            tf = t2

        elseif pulse_shape == :ThreeStep
            if phase_correction
                k  =  1 / (1 - exp(d * first_step_Du))
                kd = -1 / (exp(-d * third_step_Du) - 1)
            else
                k  =  abs(1 / (1 - exp(d * first_step_Du)))
                kd = -abs(1 / (exp(-d * third_step_Du) - 1))
            end

            t1 = ti + first_step_Du
            t2 = ti + Du
            t3 = t2 + third_step_Du
            m1 = (t .>= ti) .& (t .<= t1)
            m2 = (t .>  t1) .& (t .<= t2)
            m3 = (t .>  t2) .& (t .<= t3)
            m4 =  t .>  t3

            a[m1] .= cal.(amp * k, ti, 0, t[m1])
            a1 = cal(amp * k, ti, 0, t1)

            a[m2] .= cal.(amp, t1, a1, t[m2])
            a2 = cal(amp, t1, a1, t2)

            a[m3] .= cal.(amp * kd, t2, a2, t[m3])
            a3 = cal(amp * kd, t2, a2, t3)

            a[m4] .= cal.(0, t3, a3, t[m4])

            pulse_amp[m1] .= k;  pulse_amp[m2] .= 1; pulse_amp[m3] .= kd
            tf = t3

        else
            error("pulse_shape must be :Square, :TwoStep, or :ThreeStep (got $pulse_shape)")
        end

        return (
            t = t,
            a = a,
            n = abs2.(a),
            pulse_timeamp = pulse_amp,
            ti = float(ti),
            tf = tf,
        )
    end

end # module ResonatorWaveguide
