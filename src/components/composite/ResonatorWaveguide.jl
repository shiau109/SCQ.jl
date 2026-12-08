module ResonatorWaveguide
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export ResonatorWaveguidePhyParams
    export coherent_resonator_field, shaped_readout_field
    export amp_func, photon_to_resonator_drive_amp, resonator_drive_amp_to_photon
    export make_alpha_interp

    # Composite component describing the resonator <-> environment (waveguide)
    # coupling. Only the external coupling rate `kappa_c` lives here, since it
    # originates from the resonator-environment interaction. The intrinsic
    # internal loss `kappa_i` is a property of the resonator itself and lives
    # on `ResonatorPhyParams`.
    Base.@kwdef struct ResonatorWaveguidePhyParams
        kappa_c::Float64 = 0.0       # External coupling rate (GHz)
    end

    # The three helpers below assume a RESONANT drive (Delta = 0) and decay at the
    # total rate kappa = kappa_c + kappa_i, the rate `coherent_resonator_field`
    # and `shaped_readout_field` use. `kappa_i` is a keyword (default 0) because
    # it lives on `ResonatorPhyParams`, not on the waveguide: pass
    # `kappa_i = res_phys.kappa_i` whenever it is nonzero, or the photon number
    # disagrees with those fields by (kappa_c / kappa)^2.

    """
        amp_func(wg_phys, drive_phys, t; kappa_i = 0.0)

    Drive amplitude times the resonant ring-up envelope `1 - exp(-kappa t / 2)`,
    `kappa = kappa_c + kappa_i`.
    """
    function amp_func(wg_phys::ResonatorWaveguidePhyParams, drive_phys, t::Float64;
                      kappa_i::Real = 0.0)
        return drive_phys.amplitude * (1 - exp(-(wg_phys.kappa_c + kappa_i) * t / 2.0))
    end

    """
        photon_to_resonator_drive_amp(n_photon, wg_phys; kappa_i = 0.0)

    Drive amplitude whose resonant steady state holds `n_photon` photons:
    `sqrt(n_photon) * kappa / 2`, `kappa = kappa_c + kappa_i`.
    """
    function photon_to_resonator_drive_amp(n_photon::Real, wg_phys::ResonatorWaveguidePhyParams;
                                           kappa_i::Real = 0.0)
        return sqrt(n_photon) * (wg_phys.kappa_c + kappa_i) / 2.0
    end

    """
        resonator_drive_amp_to_photon(wg_phys, drive_phys; kappa_i = 0.0)

    Resonant steady-state photon number of a drive: `(2 epsilon / kappa)^2`,
    `kappa = kappa_c + kappa_i`.
    """
    function resonator_drive_amp_to_photon(wg_phys::ResonatorWaveguidePhyParams, drive_phys;
                                           kappa_i::Real = 0.0)
        return (2.0 * drive_phys.amplitude / (wg_phys.kappa_c + kappa_i))^2
    end

    """
        coherent_resonator_field(res_phys, wg_phys, drive_phys, t, a_0=0.0)

    Closed-form intracavity coherent-state amplitude alpha(t) for a driven, lossy
    resonator under the SCQ.jl direct-drive convention
    `da/dt = -i Delta a - (kappa/2) a - i epsilon`,
    where `Delta = omega_r - omega_d`, `epsilon = drive_phys.amplitude` and the
    total decay rate `kappa = kappa_c + kappa_i` (external `kappa_c` from
    `wg_phys::ResonatorWaveguidePhyParams`, internal `kappa_i` from `res_phys`).
    Returns the complex field alpha at time `t`, given initial value `a_0` at
    `t = 0`. Same decay as `shaped_readout_field`, whose Square pulse reproduces
    this trajectory.
    """
    function coherent_resonator_field(res_phys, wg_phys::ResonatorWaveguidePhyParams,
                                       drive_phys, t::Real, a_0::Number=0.0)
        Delta = res_phys.omega - drive_phys.omega_d
        kappa = wg_phys.kappa_c + res_phys.kappa_i
        Gamma = (kappa / 2.0) + (im * Delta)
        alpha_ss = (-im * drive_phys.amplitude) / Gamma
        return alpha_ss + (a_0 - alpha_ss) * exp(-Gamma * t)
    end

    """
        shaped_readout_field(res_phys, wg_phys, drive_phys, pulse)

    Analytic intracavity-photon evolution for square / two-step / three-step
    readout pulses with optional amplitude & phase correction.

    The single trajectory alpha(t) is computed for the detuning
    Delta = res_phys.omega - drive_phys.omega_d under the SCQ.jl direct-drive
    convention da/dt = -i Delta a - (kappa_eff/2) a - i epsilon, with
    kappa_eff = wg_phys.kappa_c + res_phys.kappa_i and epsilon = drive_phys.amplitude.
    To obtain conditional |g>/|e> responses in a dispersive setup, call this
    function twice with `omega_d` shifted by +/- chi (i.e. construct two
    `DrivingPhyParams` with different `omega_d`).

    !!! note "Drive convention"
        Matches `coherent_resonator_field`: `drive_phys.amplitude` is the direct
        cavity-drive coefficient epsilon in GHz, not the input-output field a_in.
        With `pulse.pulse_shape = :Square`, the returned `n` reproduces
        |coherent_resonator_field(...)|^2 exactly.

    # Arguments
    - `res_phys`   : `ResonatorPhyParams` (uses `omega`, `kappa_i`).
    - `wg_phys`    : `ResonatorWaveguidePhyParams` (uses `kappa_c`).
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
    function shaped_readout_field(res_phys, wg_phys::ResonatorWaveguidePhyParams,
                                   drive_phys, pulse)
        ke    = wg_phys.kappa_c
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

    """
        make_alpha_interp(ts, as) -> Function
        make_alpha_interp(L)      -> Function

    Build a linear-interpolation closure `alpha(t)` over a precomputed grid of
    times `ts` and complex amplitudes `as`. Values outside `[ts[1], ts[end]]`
    are clamped to the endpoints. The second method accepts the NamedTuple
    returned by `shaped_readout_field` (uses `L.t` and `L.a`).

    Useful for turning a discretely sampled intracavity trajectory into a
    callable suitable for `lab_frame_simulation`.
    """
    function make_alpha_interp(ts::AbstractVector{<:Real}, as::AbstractVector{<:Number})
        tsf = collect(Float64, ts)
        asf = collect(ComplexF64, as)
        tmin, tmax = tsf[1], tsf[end]
        n = length(tsf)
        return function (t::Real)
            t <= tmin && return asf[1]
            t >= tmax && return asf[end]
            i = clamp(searchsortedlast(tsf, t), 1, n - 1)
            f = (t - tsf[i]) / (tsf[i+1] - tsf[i])
            return (1 - f) * asf[i] + f * asf[i+1]
        end
    end

    make_alpha_interp(L::NamedTuple) = make_alpha_interp(L.t, L.a)

end # module ResonatorWaveguide
