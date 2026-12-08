module MISTSemiclassical

    using QuantumToolbox, LinearAlgebra

    export lab_frame_simulation, analyze_floquet_evolution

    """
        lab_frame_simulation(H_static, charge_op, ψ₀, t_list, omega_d, charge_drive_amp;
                             tstops = Float64[])

    Lab-frame Schrödinger evolution under

        H(t) = H_static + charge_drive_amp(t) · cos(omega_d · t) · charge_op

    where `charge_drive_amp(t)` is a callable returning the (real, non-negative)
    transmon charge-drive amplitude A_q(t) at time `t`. This closure should
    already include the factor `2g` mapping cavity coherent amplitude |α(t)|
    to the charge-line drive (e.g.
    `A_q = t -> 2 * coupling.g * abs(alpha(t))`).

    `tstops` are times the ODE solver must step onto, e.g. the edges of a
    discontinuous `charge_drive_amp`.
    """
    function lab_frame_simulation(H_static, charge_op, initial_state, t_list,
                                   omega_d::Real, charge_drive_amp;
                                   tstops = Float64[])
        coeff(p, t) = charge_drive_amp(t) * cos(omega_d * t)
        H_driving = QobjEvo(charge_op, coeff)
        sesolve(H_static + H_driving, initial_state, t_list;
                progress_bar = false, maxiters = 1e7, tstops = tstops)
    end

    """
        analyze_floquet_evolution(sol, tracked_modes, amp_d_grid, charge_drive_amp)

    Project sesolve states onto pre-computed Floquet modes.

    `tracked_modes[i][k]` is the k-th tracked mode at `amp_d_grid[i]`
    (output of `Floquet.propagator_track_spectrum` or
    `Floquet.propagator_track_spectrum_bare`). At each time step the slice with
    the smallest `|amp_d_grid[i] - charge_drive_amp(t)|` is selected. That
    mismatch, up to half a grid step, shows up as a beating between populated
    modes on a constant drive (see the MIST study's WORKFLOW.md, "Known
    approximations").

    Returns a matrix `pops[n_steps, n_modes]` of populations.
    """
    function analyze_floquet_evolution(sol, tracked_modes, amp_d_grid, charge_drive_amp)
        n_steps = length(sol.states)
        t_list  = sol.times[1:n_steps]

        n_modes  = length(tracked_modes[1])
        amp_grid = collect(amp_d_grid)
        pops     = zeros(Float64, n_steps, n_modes)

        for i in 1:n_steps
            A_q   = charge_drive_amp(t_list[i])
            idx   = argmin(abs.(amp_grid .- A_q))
            modes = tracked_modes[idx]
            psi   = sol.states[i].data
            for k in 1:n_modes
                pops[i, k] = abs2(dot(modes[k].data, psi))
            end
        end
        return pops
    end

end # module MISTSemiclassical
