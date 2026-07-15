# studies/parametric_drive -- study workflow (compute). See ../../CONVENTIONS.md.
#
# Requires a flux-modulated (parametrically driven) transmon + resonator
# (former category driven_q).
# Mirrors the notebook's run logic over SCQ.ParametricDrive primitives:
#   sim_mode "array"    -> precomputed wq(t) (full |cos| nonlinearity)
#   sim_mode "full"     -> ideal sine wq(t) = wq_avg + A_m cos(omega_m t)
#   sim_mode "effective"-> Bessel-RWA effective model
# single run (no [sweep]) or sweep over omega_flux / omega_m / A_m.

module ParametricStudy

    using SCQ, QuantumToolbox
    export run_parametric

    # Extract modulation params (wq_avg, A_m, omega_m) and the wq(t) array.
    function _modulation(cfg, tlist)
        Ej_max = cfg.qubit.physicsParams.Ej
        Ec     = cfg.qubit.physicsParams.Ec
        use_flux = cfg.sim_mode == "array" || isnothing(cfg.modulation)
        if use_flux
            f = cfg.flux
            wq_t, _ = generate_wq_t(tlist, f.A_flux, f.omega_flux, f.phi_flux, f.DC_flux, Ej_max, Ec)
            wq_avg, A_m, omega_m, _, _ = analyze_modulation_spectrum(tlist, wq_t)
            return (; use_flux, wq_t, wq_avg, A_m, omega_m)
        else
            m = cfg.modulation
            return (; use_flux, wq_t = nothing, wq_avg = m.wq_avg, A_m = m.A_m, omega_m = m.omega_m)
        end
    end

    """
        run_parametric(cfg) -> NamedTuple

    `cfg` from `load_parametric_config`. Returns either
    `(mode=:single, tlist, expect)` or
    `(mode=:sweep, tlist, sweep_vals, sweep_param, all_expect)`
    where state order is [|e,0>, |g,0>, |e,1>, |g,1>].
    """
    function run_parametric(cfg)
        tlist   = collect(0.0:cfg.time.dt:cfg.time.t_end)
        Ej_max  = cfg.qubit.physicsParams.Ej
        Ec      = cfg.qubit.physicsParams.Ec
        omega_r = cfg.resonator.physicsParams.omega
        g       = cfg.coupling.physicsParams.g
        kappa_r = cfg.decay.kappa_r
        gamma_q = cfg.decay.gamma_q
        ud, ude = cfg.use_dressed_initial_state, cfg.use_dressed_e_ops
        mod     = _modulation(cfg, tlist)

        if isnothing(cfg.sweep)
            sol = if cfg.sim_mode == "array"
                run_simulation_with_array(tlist, mod.wq_t; ω_r = omega_r, g = g,
                    κ_r = kappa_r, γ_q = gamma_q, use_dressed_initial_state = ud,
                    use_dressed_e_ops = ude, progress_bar = Val(false))
            elseif cfg.sim_mode == "full"
                run_sine_approx_simulation(tlist; ω_q_avg = mod.wq_avg, ω_r = omega_r,
                    g = g, κ = kappa_r, A_m = mod.A_m, ω_m = mod.omega_m,
                    use_dressed_initial_state = ud, use_dressed_e_ops = ude, progress_bar = Val(false))
            elseif cfg.sim_mode == "effective"
                run_effective_simulation(tlist; ω_q_avg = mod.wq_avg, ω_r = omega_r,
                    g = g, κ = kappa_r, A_m = mod.A_m, order = 1,
                    use_dressed_initial_state = ud, use_dressed_e_ops = ude, progress_bar = Val(false))
            else
                error("unknown sim_mode: $(cfg.sim_mode)")
            end
            return (; mode = :single, tlist = collect(sol.times),
                      expect = Array(real.(sol.expect)))   # (n_states, n_times)
        end

        # --- sweep ---
        sw         = cfg.sweep
        sweep_vals = collect(LinRange(sw.start, sw.stop, sw.num_points))
        n_states, n_times, n_sweep = 4, length(tlist), length(sweep_vals)
        all_expect = zeros(Float64, n_states, n_times, n_sweep)
        for (k, sv) in enumerate(sweep_vals)
            sol_k = if sw.param == "omega_flux"
                wq_t_k, _ = generate_wq_t(tlist, cfg.flux.A_flux, sv, cfg.flux.phi_flux,
                                          cfg.flux.DC_flux, Ej_max, Ec)
                run_simulation_with_array(tlist, wq_t_k; ω_r = omega_r, g = g,
                    κ_r = kappa_r, γ_q = gamma_q, use_dressed_initial_state = ud,
                    use_dressed_e_ops = ude, progress_bar = false)
            elseif sw.param == "omega_m"
                run_sine_approx_simulation(tlist; ω_q_avg = mod.wq_avg, ω_r = omega_r,
                    g = g, κ = kappa_r, A_m = mod.A_m, ω_m = sv,
                    use_dressed_initial_state = ud, use_dressed_e_ops = ude, progress_bar = false)
            elseif sw.param == "A_m"
                run_sine_approx_simulation(tlist; ω_q_avg = mod.wq_avg, ω_r = omega_r,
                    g = g, κ = kappa_r, A_m = sv, ω_m = mod.omega_m,
                    use_dressed_initial_state = ud, use_dressed_e_ops = ude, progress_bar = false)
            else
                error("unknown sweep param: $(sw.param)")
            end
            for s in 1:n_states
                all_expect[s, :, k] = real.(sol_k.expect[s, :])
            end
        end
        return (; mode = :sweep, tlist = tlist, sweep_vals = sweep_vals,
                  sweep_param = sw.param, all_expect = all_expect)
    end

end # module ParametricStudy
