# studies/floquet_hybridization -- study workflow (compute). See ../../CONVENTIONS.md.
#
# Driven-transmon Floquet analysis vs charge drive amplitude, WITHOUT any time
# evolution (this is the MIST study's Stage A plus a hybridization observable;
# no sesolve / projection sweep). Two representations of the same Floquet data:
#
#   1. Quasienergy spectrum: tracked quasienergies of all modes vs drive amp
#      (the usual fan chart).
#   2. Hybridization Theta (arXiv:2501.09161, Eq. S30):
#          Theta_c(amp) = 1 - |<c|psi_best>|^2
#      where |c> is the reference computational state and |psi_best> is the
#      Floquet mode with the highest overlap with |c>. Away from resonance
#      Theta ~ 0; at a multi-excitation resonance the mode is an equal
#      superposition with a non-computational state and Theta -> 1/2.
#      Computed for every tracked mode; the export plots modes 0 and 1
#      ("0 vs not-0" and "1 vs not-1").
#
# The reference state |c> depends on cfg.floquet.reference:
#   - "bare"      : fixed amp = 0 Floquet mode mapped to the bare transmon
#                   eigenstate (paper-like, but WITHOUT the AC-Stark
#                   polynomial-fit correction of arXiv:2501.09161 Eq. S38 --
#                   at strong drive the smooth Stark background mixes into
#                   Theta on top of the resonance features).
#   - "adiabatic" : previous amp step's tracked mode (step-to-step
#                   diabaticity; near 0 except while crossing an
#                   anticrossing, so resonances appear as narrow spikes;
#                   magnitude depends on charge_amp_step).
#
# Required device parameters: transmon qubit (Ec, Ej, ng) + drive (omega_d).
# Built on SCQ primitives; promote into src/ only once mature and reused by a
# second study.

module FloquetHybridizationStudy

    using SCQ, QuantumToolbox, LinearAlgebra
    export run_floquet_hybridization

    # Floquet spectrum + hybridization for a single n_g on a fixed amp grid.
    #
    # Two phases, because they have different parallelism:
    #   1. Eigenbasis (expensive, embarrassingly parallel) -- one
    #      `floquet_propagator` call per amp, each writing its own slot of
    #      raw_eigenvals / raw_modes. Threaded over the amp grid, which is the
    #      long axis (hundreds of amps vs a handful of n_g values), so it
    #      saturates any core count. Same BLAS-pinning discipline as
    #      studies/mist/workflow.jl: eigensolves call multi-threaded BLAS by
    #      default, so drop it to 1 thread while our own threads are live.
    #   2. Tracking (cheap, inherently serial) -- the "adiabatic" reference
    #      compares each amp against the previous step's tracked mode, so this
    #      pass walks the amps in order. Only dot products, no solver calls.
    function _floquet_hybridization_for_ng(qubit_phys, qubit_sim, omega_d,
                                           amps, references; verbose = false)
        H, n_charge, _ = build_transmon_hamiltonian(qubit_phys, qubit_sim)

        mapping, _, _, _, ψ_bare =
            propagator_bare_mapping(H, n_charge, omega_d; verbose = false)

        n_amp    = length(amps)
        n_states = size(H, 1)
        n_modes  = length(mapping)

        # ---- Phase 1: per-amp eigenbasis (threaded over amps) -------------
        raw_eigenvals = Array{Float64}(undef, n_amp, n_states)
        raw_modes     = Array{ComplexF64}(undef, n_amp, n_states, n_states)

        function _solve_amp!(i)
            λ, ψ, _ = floquet_propagator(H, n_charge, omega_d, amps[i];
                                         verbose = false)
            @views raw_eigenvals[i, :] .= real.(λ)
            for j in 1:n_states
                @views raw_modes[i, j, :] .= ψ[j].data
            end
            return
        end

        nthreads    = Threads.nthreads()
        use_threads = nthreads > 1 && n_amp > 1
        if use_threads
            verbose && println("    solving $n_amp amps on $nthreads threads")
            blas_prev = BLAS.get_num_threads()
            BLAS.set_num_threads(1)
            try
                Threads.@threads :static for i in 1:n_amp
                    _solve_amp!(i)
                end
            finally
                BLAS.set_num_threads(blas_prev)
            end
        else
            verbose && println("    solving $n_amp amps serially")
            for i in 1:n_amp
                _solve_amp!(i)
            end
        end

        # ---- Phase 2: mode tracking + hybridization (serial in amp) -------
        quasienergies = Dict(ref => Matrix{Float64}(undef, n_amp, n_modes)
                             for ref in references)
        hybridization = Dict(ref => Matrix{Float64}(undef, n_amp, n_modes)
                             for ref in references)

        # Fixed amp = 0 reference modes, ordered as bare transmon states 0..n-1.
        ψ_ref_bare = [ψ_bare[mapping[k]].data for k in 1:n_modes]
        # Running eigvec index per mode for the "adiabatic" reference.
        cur_adi = copy(mapping)

        verbose && println("    tracking $n_modes modes over $n_amp amps ",
                           "(references: ", join(references, ", "), ")")

        for i in 1:n_amp
            for ref in references
                for k in 1:n_modes
                    rv = if ref == "bare"
                        ψ_ref_bare[k]
                    elseif ref == "adiabatic"
                        i == 1 ? ψ_ref_bare[k] :
                                 @view raw_modes[i - 1, cur_adi[k], :]
                    else
                        error("_floquet_hybridization_for_ng: unknown reference " *
                              "\"$ref\" -- add a branch here for new references")
                    end
                    bestj, bestov = 1, 0.0
                    for j in 1:n_states
                        ov = abs2(dot(rv, @view raw_modes[i, j, :]))
                        if ov > bestov; bestov = ov; bestj = j; end
                    end
                    quasienergies[ref][i, k] = raw_eigenvals[i, bestj]
                    hybridization[ref][i, k] = 1.0 - bestov
                    ref == "adiabatic" && (cur_adi[k] = bestj)
                end
            end
        end

        return (; quasienergies, hybridization, mapping)
    end

    # Number of levels bound inside the Josephson well, from the harmonic
    # count omega_q/Ec with omega_q = sqrt(8 Ej Ec) - Ec. Resonances into
    # states near the top of the well are the whole point of the study, so a
    # truncation below this count silently removes the physics being looked
    # for -- exactly the failure mode that makes MIST's n_energy_cut = 12
    # blind here.
    _bound_levels(ej_ec_ratio) = sqrt(8 * ej_ec_ratio) - 1

    """
        run_floquet_hybridization(cfg; verbose=false) -> NamedTuple

    `cfg` from `load_floquet_hybridization_config`. Sweeps the Cartesian grid
    of `(n_g, ej_ec_ratio)` -- each defaulting to the device's own value when
    its axis is absent -- and at every point computes the Floquet modes of the
    driven transmon on the charge-amp grid
    `0 : charge_amp_step : charge_amp_max`, tracking all modes for every
    reference in `cfg.floquet.reference`. `Ec` is held fixed and
    `Ej = ej_ec_ratio * Ec` (the experimentally accessible knob). Returns:

    - `amp_grid`    : charge drive amplitudes zeta (GHz, length n_amp)
    - `omega_d`     : drive frequency (GHz)
    - `n_g_axis`, `ej_ec_ratio_axis` : the two swept axes
    - `references`  : the computed reference names
    - `points`      : Vector of per-point NamedTuples carrying `n_g`,
                      `ej_ec_ratio`, `Ej`, `omega_q`, `omega_d_over_omega_q`,
                      `ng_idx`, `ratio_idx`, `delta_omega_ratio` (Eq. S37, per
                      amp), `mapping`, and the `quasienergies` /
                      `hybridization` Dicts (reference name -> (n_amp,
                      n_modes) matrix)

    NOTE: `omega_q` depends on `Ej`, so `delta_omega_ratio` is per-point. Eq.
    S37 diverges as `omega_d -> omega_q`; see the warning emitted for points
    that approach it.
    """
    function run_floquet_hybridization(cfg; verbose::Bool = false)
        cfg.floquet.method == "propagator" ||
            error("run_floquet_hybridization: only floquet.method = " *
                  "\"propagator\" is supported (got \"$(cfg.floquet.method)\")")

        qubit_phys = TransmonPhyParams(; cfg.qubit.physicsParams...)
        qubit_sim  = cfg.qubit.simParams === nothing ? TransmonSimParams() :
                     TransmonSimParams(; cfg.qubit.simParams...)
        omega_d    = Float64(cfg.drive.physicsParams.omega_d)
        references = collect(String, cfg.floquet.reference)

        amp_grid = collect(range(0.0, step = cfg.floquet.charge_amp_step,
                                 stop = cfg.floquet.charge_amp_max))

        # Axes. Either falls back to the device's own value when absent.
        device_ratio = qubit_phys.Ej / qubit_phys.Ec
        ngs = cfg.sweep === nothing ? [Float64(qubit_phys.ng)] :
              collect(Float64, cfg.sweep.n_g)
        ratios = (cfg.sweep === nothing || cfg.sweep.ej_ec_ratio === nothing) ?
                 [device_ratio] : collect(Float64, cfg.sweep.ej_ec_ratio)

        # --- Truncation guard ------------------------------------------------
        # Warn (not error -- truncation is a legitimate convergence knob) when
        # the configured cut cannot even hold the bound states at the largest
        # swept ratio.
        if qubit_sim.n_energy_cut !== nothing
            need = ceil(Int, _bound_levels(maximum(ratios)))
            if qubit_sim.n_energy_cut < need
                @warn """
                n_energy_cut is below the Josephson-well level count at the largest \
                swept Ej/Ec -- resonances into near-top-of-well states will be \
                missing from the result, silently.
                """ n_energy_cut = qubit_sim.n_energy_cut max_ej_ec_ratio = maximum(ratios) bound_levels_needed = need
            end
        end

        # --- Point list (Cartesian grid, n_g outer / ratio inner) ------------
        points = Vector{NamedTuple}(undef, length(ngs) * length(ratios))
        p = 0
        for (m, ng) in enumerate(ngs), (r, ratio) in enumerate(ratios)
            p += 1
            Ej = ratio * qubit_phys.Ec
            omega_q, _ = transmon_approx(Ej, qubit_phys.Ec)

            # Eq. S37: delta_omega/omega_q = zeta^2 w^2 / (8 (w^2 - w_q^2)^2).
            # The denominator vanishes as the drive approaches the qubit, so
            # this perturbative expression is meaningless there. Flag it rather
            # than emit a silently absurd power axis.
            if abs(omega_d - omega_q) < 0.05 * omega_q
                @warn """
                Drive is within 5% of omega_q at this point: the drive directly \
                Rabi-drives |0>-|1>, and the Eq. S37 Stark ratio diverges. Theta \
                here reflects near-resonant driving, not a multi-excitation \
                resonance; use zeta (not delta_omega/omega_q) as the power axis.
                """ ej_ec_ratio = ratio omega_q = omega_q omega_d_over_omega_q = omega_d / omega_q
            end
            delta_omega_ratio = [amp^2 * omega_d^2 /
                                 (8 * (omega_d^2 - omega_q^2)^2) for amp in amp_grid]

            verbose && println("[floquet_hybridization] point $p/",
                               length(points), ": n_g = $ng, Ej/Ec = ",
                               round(ratio; digits = 3), " (omega_d/omega_q = ",
                               round(omega_d / omega_q; digits = 4), ")")

            qphys = TransmonPhyParams(Ec = qubit_phys.Ec, Ej = Ej, ng = ng)
            res = _floquet_hybridization_for_ng(qphys, qubit_sim, omega_d,
                                                amp_grid, references; verbose)
            points[p] = (; n_g = ng, ej_ec_ratio = ratio, Ej = Ej, omega_q,
                           omega_d_over_omega_q = omega_d / omega_q,
                           ng_idx = m, ratio_idx = r, delta_omega_ratio,
                           res.quasienergies, res.hybridization, res.mapping)
        end

        return (; amp_grid, omega_d, references, points,
                  n_g_axis = ngs, ej_ec_ratio_axis = ratios)
    end

end # module FloquetHybridizationStudy
