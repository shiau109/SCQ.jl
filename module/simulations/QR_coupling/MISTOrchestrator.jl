module MISTOrchestrator

    using QuantumToolbox, LinearAlgebra
    using ..Transmon, ..Resonator, ..TransmonResonator, ..Driving, ..ResonatorWaveguide
    using ..MISTStorage
    using ..SimulationConfig: expand_sweep
    using ..MISTSemiclassical: lab_frame_simulation, analyze_floquet_evolution
    using ..Floquet: propagator_bare_mapping, propagator_track_spectrum,
                     propagator_track_spectrum_bare

    export build_physics, max_drive_amp_for_sweep, charge_amp_grid_for_sweep
    export run_stage_a, run_stage_b, run_mist_task, mist_params_hash

    # =====================================================================
    # Physics struct construction from a cfg returned by `load_mist_config`
    # =====================================================================

    """
        build_physics(cfg) -> NamedTuple

    Materialize physics + numerics structs from a `load_mist_config` config.

    Returns `(qubit_phys, qubit_sim, resonator, coupling, drive, waveguide,
    pulse, has_pulse)` where `pulse` is a `PulseShapeParams` or `nothing`.
    """
    function build_physics(cfg)
        qubit_phys = TransmonPhyParams(; cfg.qubit.physicsParams...)
        qubit_sim  = TransmonSimParams(; cfg.qubit.simParams...)
        resonator  = ResonatorPhyParams(; cfg.resonator.physicsParams...)
        coupling   = TransmonResonatorPhyParams(; cfg.coupling.physicsParams...)
        drive      = DrivingPhyParams(; cfg.drive.physicsParams...)
        waveguide  = ResonatorWaveguidePhyParams(; cfg.waveguide.physicsParams...)
        has_pulse  = cfg.pulse !== nothing
        pulse      = has_pulse ? PulseShapeParams(; cfg.pulse...) : nothing
        return (; qubit_phys, qubit_sim, resonator, coupling, drive, waveguide,
                  pulse, has_pulse)
    end

    # =====================================================================
    # Per-point intracavity field & maximum drive amplitude
    # =====================================================================

    """
        max_alpha_for_point(phys, point) -> Float64

    Maximum |alpha(t)| over the simulation window for a single sweep point.

    The point's `transmission_amp` overrides `phys.drive.amplitude`. In the
    pulse branch, both `|g>` and `|e>` trajectories (resonator omega shifted by
    `0` / `-2*X_eff`) are evaluated and the larger maximum is returned.
    """
    function max_alpha_for_point(phys, point)
        drive_pt = DrivingPhyParams(omega_d   = phys.drive.omega_d,
                                    amplitude = point.transmission_amp)
        if phys.has_pulse
            X_eff = phys.coupling.X_eff
            res_g = ResonatorPhyParams(omega = phys.resonator.omega,
                                       kappa_i = phys.resonator.kappa_i)
            res_e = ResonatorPhyParams(omega = phys.resonator.omega - 2 * X_eff,
                                       kappa_i = phys.resonator.kappa_i)
            L_g = shaped_readout_field(res_g, phys.waveguide, drive_pt, phys.pulse)
            L_e = shaped_readout_field(res_e, phys.waveguide, drive_pt, phys.pulse)
            return max(maximum(abs, L_g.a), maximum(abs, L_e.a))
        else
            # Closed-form steady state under the ramp-up convention; sampled at
            # t = 10/kappa_c, well into steady state. Matches the heuristic in
            # MIST/sesolve.ipynb.
            t_ss = 10.0 / phys.waveguide.kappa_c
            return abs(coherent_resonator_field(phys.resonator, phys.waveguide,
                                                drive_pt, t_ss))
        end
    end

    """
        max_drive_amp_for_sweep(phys, points) -> Float64

    Maximum charge-basis drive amplitude `2*g*max_t|alpha(t)|` over the entire
    expanded sweep (option (a) policy: a single grid is used for every n_g).
    """
    function max_drive_amp_for_sweep(phys, points)
        max_alpha = 0.0
        for p in points
            max_alpha = max(max_alpha, max_alpha_for_point(phys, p))
        end
        return photon_to_charge_drive_amp(max_alpha^2, phys.coupling.g)
    end

    """
        charge_amp_grid_for_sweep(phys, points, charge_amp_step) -> AbstractRange

    Uniform grid `0 : charge_amp_step : max_drive_amp`. Always starts at 0
    (the bare-reference anchor) and includes at least one point.
    """
    function charge_amp_grid_for_sweep(phys, points, charge_amp_step::Real)
        Amax = max_drive_amp_for_sweep(phys, points)
        Amax <= 0 && return range(0.0, step = float(charge_amp_step), length = 1)
        return range(0.0, step = float(charge_amp_step), stop = float(Amax))
    end

    # =====================================================================
    # Hashing
    # =====================================================================

    """
        mist_params_hash(cfg) -> String

    Stable 16-hex hash over the physics + numerics + sweep portions of `cfg`.
    Excludes `metadata` (descriptive only). Used as the global `params_hash`
    for every artifact produced by this task.
    """
    function mist_params_hash(cfg)
        return params_hash(
            cfg.qubit, cfg.resonator, cfg.coupling, cfg.drive, cfg.waveguide,
            cfg.floquet, cfg.pulse, cfg.time, cfg.sweep,
        )
    end

    # =====================================================================
    # Stage A: per-n_g Floquet spectrum
    # =====================================================================

    """
        run_stage_a(cfg; data_root, device_name, task_name, verbose=false)
            -> NamedTuple

    Compute (or reuse) the Stage-A artifact `floquet.h5` for a MIST task.

    Steps:
    1. Build physics structs from `cfg`.
    2. Expand the sweep, compute the shared `charge_amp_grid` over all points.
    3. For each unique `n_g`, build the transmon Hamiltonian, then run
       `propagator_bare_mapping` followed by `propagator_track_spectrum`
       (`reference = "adiabatic"`) or `propagator_track_spectrum_bare`
       (`reference = "bare"`).
    4. Persist via `write_floquet`; emit a `meta.json` sidecar.

    `floquet.method` must be `"propagator"` (the unified API does not return
    `tracked_modes` for Shirley, which we need downstream).

    Returns:
      `(paths, charge_amp_grid, max_drive_amp, per_ng, params_hash, decision)`
    where `decision` is `:write` if the file was (re)generated, `:skip` if a
    valid cache hit was reused.
    """
    function run_stage_a(cfg; data_root::AbstractString,
                              device_name::AbstractString,
                              task_name::AbstractString,
                              verbose::Bool = false)
        cfg.floquet.method == "propagator" ||
            error("run_stage_a: only floquet.method = \"propagator\" is supported " *
                  "(got \"$(cfg.floquet.method)\"). The Shirley path of the unified " *
                  "API does not return tracked_modes, which Stage B needs.")

        phys   = build_physics(cfg)
        points = expand_sweep(cfg.sweep)
        paths  = task_paths(data_root, device_name, task_name)
        amp_grid = charge_amp_grid_for_sweep(phys, points, cfg.floquet.charge_amp_step)
        max_drive_amp = isempty(amp_grid) ? 0.0 : last(amp_grid)
        phash = mist_params_hash(cfg)

        verbose && println("[Stage A] charge_amp_grid: 0 .. ",
                           round(max_drive_amp; sigdigits = 6),
                           " (step = ", cfg.floquet.charge_amp_step,
                           ", n_amp = ", length(amp_grid), ")")

        # Cache check via the standard preflight machinery.
        decisions = overwrite_preflight!(
            [(paths.floquet_h5, phash)],
            cfg.sweep.overwrite_policy,
        )
        action = decisions[paths.floquet_h5]

        if action == :skip && isfile(paths.floquet_h5)
            verbose && println("[Stage A] cache hit: ", paths.floquet_h5)
            data = read_floquet(paths.floquet_h5)
            return (; paths, charge_amp_grid = collect(amp_grid),
                      max_drive_amp, per_ng = data.per_ng,
                      params_hash = phash, decision = :skip)
        end

        # Compute the spectrum for each unique n_g (preserving first-seen order).
        unique_ngs = _unique_ngs(points)
        per_ng = NamedTuple[]
        for (ng_idx, ng) in unique_ngs
            verbose && println("[Stage A] n_g = $ng (ng_idx = $ng_idx)")
            qphys = TransmonPhyParams(Ec = phys.qubit_phys.Ec,
                                      Ej = phys.qubit_phys.Ej,
                                      ng = ng)
            H, n_charge, _ = build_transmon_hamiltonian(qphys, phys.qubit_sim)

            mapping, _, _, _, _ =
                propagator_bare_mapping(H, n_charge, phys.drive.omega_d;
                                        verbose = false)

            if cfg.floquet.reference == "adiabatic"
                eigenvals, tracked_modes, final_idx =
                    propagator_track_spectrum(H, n_charge, phys.drive.omega_d,
                                              collect(amp_grid), mapping;
                                              verbose = verbose)
            else  # "bare"
                eigenvals, tracked_modes, final_idx =
                    propagator_track_spectrum_bare(H, n_charge, phys.drive.omega_d,
                                                   collect(amp_grid), mapping;
                                                   verbose = verbose)
            end

            push!(per_ng, (
                n_g           = ng,
                ng_idx        = ng_idx,
                eigenvals     = eigenvals,
                tracked_modes = tracked_modes,
                mapping       = mapping,
                final_mapping = final_idx,
            ))
        end

        # Persist.
        write_floquet(paths.floquet_h5;
                      params_hash     = phash,
                      omega_d         = phys.drive.omega_d,
                      method          = cfg.floquet.method,
                      reference       = cfg.floquet.reference,
                      charge_amp_grid = amp_grid,
                      per_ng          = per_ng)

        write_meta(paths.meta;
                   experiment_name = cfg.metadata === nothing ? task_name :
                                     get(cfg.metadata, :experiment_name, task_name),
                   device_name     = device_name,
                   task_name       = task_name,
                   stage           = "A",
                   params_hash     = phash,
                   omega_d         = phys.drive.omega_d,
                   max_drive_amp   = max_drive_amp,
                   n_amp           = length(amp_grid),
                   n_ng            = length(per_ng),
                   floquet         = cfg.floquet)

        verbose && println("[Stage A] wrote ", paths.floquet_h5)
        return (; paths, charge_amp_grid = collect(amp_grid),
                  max_drive_amp, per_ng,
                  params_hash = phash, decision = :write)
    end

    # =====================================================================
    # Helpers
    # =====================================================================

    # Order-preserving unique n_g list. Returns Vector{Tuple{Int,Float64}} of
    # (ng_idx, n_g), where ng_idx is the original grid-axis index when
    # available (grid mode), otherwise a fresh 1-based counter (list mode).
    function _unique_ngs(points)
        out  = Tuple{Int,Float64}[]
        seen = Dict{Float64,Bool}()
        counter = 0
        for p in points
            haskey(seen, p.n_g) && continue
            seen[p.n_g] = true
            counter += 1
            idx = hasproperty(p, :ng_idx) ? p.ng_idx : counter
            push!(out, (idx, p.n_g))
        end
        # Sort by ng_idx so the floquet.h5 group order is deterministic.
        sort!(out, by = x -> x[1])
        return out
    end

    # Tracked-modes from `run_stage_a` may be either a `Vector{Vector{Qobj}}`
    # (fresh in-memory result) or a 3-D `(n_amp, n_modes, n_states)` ComplexF64
    # array (re-read from `floquet.h5`). `analyze_floquet_evolution` calls
    # `.data` on each entry, so we wrap raw vectors in `Qobj`.
    function _normalize_tracked_modes(tm)
        if tm isa AbstractArray{<:Number, 3}
            n_amp, n_modes, n_states = size(tm)
            out = Vector{Vector{Any}}(undef, n_amp)
            for i in 1:n_amp
                out[i] = [Qobj(ComplexF64.(tm[i, k, :])) for k in 1:n_modes]
            end
            return out
        else
            return tm
        end
    end

    # =====================================================================
    # Stage B/C: per-point sesolve + Floquet projection + summary
    # =====================================================================

    """
        run_stage_b(cfg; data_root, device_name, task_name, stage_a, verbose=false)
            -> NamedTuple

    For every expanded sweep point, run the lab-frame sesolve under the
    point's `transmission_amp`, project onto the per-`n_g` Floquet modes from
    `stage_a`, and persist the per-point and (in grid mode) summary
    artifacts.

    Initial states are the bare basis states `|0>` and `|1>` of the transmon
    Hamiltonian, stored under `init_00` / `init_01`.

    In the pulse branch the |g>/|e> trajectories use a resonator detuned by
    `0` / `-2*X_eff` (matching `MIST/sesolve.ipynb`); in the constant branch
    a single `coherent_resonator_field` is used for both inits.

    Returns:
      `(paths, points, t_list, decisions)` — `decisions[path]` is `:write`
      or `:skip` for each candidate artifact.
    """
    function run_stage_b(cfg; data_root::AbstractString,
                              device_name::AbstractString,
                              task_name::AbstractString,
                              stage_a,
                              verbose::Bool = false)
        phys   = build_physics(cfg)
        points = expand_sweep(cfg.sweep)
        paths  = task_paths(data_root, device_name, task_name)
        phash  = stage_a.params_hash
        amp_grid = stage_a.charge_amp_grid

        # Time grid (matches MIST/sesolve.ipynb).
        use_pulse = phys.has_pulse
        stop_time = use_pulse ? phys.pulse.time : cfg.time.stop_time
        T_period  = 2π / phys.drive.omega_d
        t_list    = collect(range(0.0,
                                  step = T_period * cfg.time.period_multiplier,
                                  stop = float(stop_time)))
        n_t = length(t_list)

        # Per-n_g lookup: tracked modes (normalized) + cached Hamiltonian.
        per_ng_modes = Dict{Float64, Any}()
        H_cache      = Dict{Float64, NamedTuple}()
        for entry in stage_a.per_ng
            per_ng_modes[entry.n_g] = _normalize_tracked_modes(entry.tracked_modes)
            qphys = TransmonPhyParams(Ec = phys.qubit_phys.Ec,
                                      Ej = phys.qubit_phys.Ej,
                                      ng = entry.n_g)
            H, n_charge, _ = build_transmon_hamiltonian(qphys, phys.qubit_sim)
            H_cache[entry.n_g] = (H = H, n_charge = n_charge)
        end
        n_states = size(first(values(H_cache)).H, 1)
        n_modes  = length(per_ng_modes[first(keys(per_ng_modes))][1])

        # Initial states: bare |0>, |1>.
        inits_idx = [0, 1]
        ψ_init = Dict(i => basis(n_states, i) for i in inits_idx)

        # ---- Overwrite preflight (batched) ---------------------------------
        candidates = Tuple{String, Union{String, Nothing}}[]
        if cfg.sweep.mode == "grid"
            for p in points
                push!(candidates, (grid_point_h5(paths, p), phash))
            end
            push!(candidates, (paths.grid_summary_h5, phash))
        else
            for p in points
                pp = point_paths(paths, p)
                push!(candidates, (pp.evolution,   phash))
                push!(candidates, (pp.populations, phash))
            end
        end
        decisions = overwrite_preflight!(candidates, cfg.sweep.overwrite_policy)

        # ---- Grid-mode summary cache hit: short-circuit --------------------
        if cfg.sweep.mode == "grid" && decisions[paths.grid_summary_h5] == :skip &&
           isfile(paths.grid_summary_h5)
            verbose && println("[Stage B] cache hit on grid summary: ",
                               paths.grid_summary_h5)
            return (; paths, points, t_list, decisions)
        end

        # ---- Pre-allocate grid summary buffers -----------------------------
        local n_g_axis, transmission_amp_axis, grid_pops, grid_nbar
        if cfg.sweep.mode == "grid"
            n_g_axis              = sort!(unique([p.n_g for p in points]))
            transmission_amp_axis = sort!(unique([p.transmission_amp for p in points]))
            n_ng  = length(n_g_axis); n_amp = length(transmission_amp_axis)
            grid_pops = Dict(i => zeros(Float64, n_ng, n_amp, n_t, n_modes)
                             for i in inits_idx)
            grid_nbar = Dict(i => zeros(Float64, n_ng, n_amp, n_t)
                             for i in inits_idx)
        end

        # ---- Main sweep ----------------------------------------------------
        for (k, p) in enumerate(points)
            # In list mode, we can skip the point only when both per-point
            # files are valid cache hits. In grid mode we always recompute
            # because the summary needs every point.
            if cfg.sweep.mode == "list"
                pp = point_paths(paths, p)
                if decisions[pp.evolution] == :skip && decisions[pp.populations] == :skip
                    verbose && println("[Stage B] $k/$(length(points)): cache hit, skipping point")
                    continue
                end
            end

            verbose && println("[Stage B] $k/$(length(points)): n_g=$(p.n_g)",
                               ", transmission_amp=$(p.transmission_amp)")

            # Per-point drive + alpha trajectories.
            drive_pt = DrivingPhyParams(omega_d   = phys.drive.omega_d,
                                        amplitude = p.transmission_amp)
            local alpha_g, alpha_e
            if use_pulse
                X_eff = phys.coupling.X_eff
                res_g = ResonatorPhyParams(omega   = phys.resonator.omega,
                                           kappa_i = phys.resonator.kappa_i)
                res_e = ResonatorPhyParams(omega   = phys.resonator.omega - 2 * X_eff,
                                           kappa_i = phys.resonator.kappa_i)
                L_g = shaped_readout_field(res_g, phys.waveguide, drive_pt, phys.pulse)
                L_e = shaped_readout_field(res_e, phys.waveguide, drive_pt, phys.pulse)
                alpha_g = make_alpha_interp(L_g)
                alpha_e = make_alpha_interp(L_e)
            else
                f = t -> coherent_resonator_field(phys.resonator, phys.waveguide,
                                                  drive_pt, t)
                alpha_g = f
                alpha_e = f
            end
            alpha_for = Dict(0 => alpha_g, 1 => alpha_e)

            # Hamiltonian + tracked modes for this n_g.
            Hc    = H_cache[p.n_g]
            modes = per_ng_modes[p.n_g]

            # Per-init solve + projection.
            states_per_init = Dict{Int, Any}()
            pops_per_init   = Dict{Int, Matrix{Float64}}()
            n_bar_per_init  = Dict{Int, Vector{Float64}}()
            for i in inits_idx
                α   = alpha_for[i]
                A_q = t -> 2 * phys.coupling.g * abs(α(t))
                sol = lab_frame_simulation(Hc.H, Hc.n_charge, ψ_init[i],
                                           t_list, phys.drive.omega_d, A_q)
                pops = analyze_floquet_evolution(sol, modes, amp_grid, A_q)
                states_per_init[i] = sol.states
                pops_per_init[i]   = pops
                n_bar_per_init[i]  = [abs2(α(t)) for t in t_list]
            end

            alpha_g_vec = ComplexF64[alpha_g(t) for t in t_list]
            alpha_e_vec = use_pulse ? ComplexF64[alpha_e(t) for t in t_list] : alpha_g_vec

            inits_states = Dict{Int, NamedTuple}(
                i => (states = states_per_init[i],) for i in inits_idx)
            inits_pops = Dict{Int, NamedTuple}(
                i => (floquet_pops = pops_per_init[i],) for i in inits_idx)

            if cfg.sweep.mode == "grid"
                ev_path = grid_point_h5(paths, p)
                if decisions[ev_path] == :write
                    write_evolution(ev_path;
                        params_hash = phash, point = p,
                        omega_d = phys.drive.omega_d, times = t_list,
                        inits   = inits_states,
                        n_bar_g = n_bar_per_init[0], n_bar_e = n_bar_per_init[1],
                        alpha_g = alpha_g_vec,       alpha_e = alpha_e_vec)
                end
                # Accumulate into summary buffers.
                for i in inits_idx
                    grid_pops[i][p.ng_idx, p.amp_idx, :, :] = pops_per_init[i]
                    grid_nbar[i][p.ng_idx, p.amp_idx, :]    = n_bar_per_init[i]
                end
            else  # list
                pp = point_paths(paths, p)
                if decisions[pp.evolution] == :write
                    write_evolution(pp.evolution;
                        params_hash = phash, point = p,
                        omega_d = phys.drive.omega_d, times = t_list,
                        inits   = inits_states,
                        n_bar_g = n_bar_per_init[0], n_bar_e = n_bar_per_init[1],
                        alpha_g = alpha_g_vec,       alpha_e = alpha_e_vec)
                end
                if decisions[pp.populations] == :write
                    write_populations(pp.populations;
                        params_hash = phash, point = p, times = t_list,
                        inits   = inits_pops,
                        n_bar_g = n_bar_per_init[0], n_bar_e = n_bar_per_init[1])
                end
            end
        end

        # ---- Grid summary write --------------------------------------------
        if cfg.sweep.mode == "grid" && decisions[paths.grid_summary_h5] == :write
            write_grid_summary(paths.grid_summary_h5;
                params_hash = phash, omega_d = phys.drive.omega_d,
                n_g_axis = n_g_axis,
                transmission_amp_axis = transmission_amp_axis,
                times = t_list,
                pops_by_init  = grid_pops,
                n_bar_by_init = grid_nbar)
            verbose && println("[Stage B] wrote ", paths.grid_summary_h5)
        end

        return (; paths, points, t_list, decisions)
    end

    # =====================================================================
    # Top-level driver: Stage A then Stage B
    # =====================================================================

    """
        run_mist_task(cfg; data_root, device_name, task_name, verbose=false)
            -> NamedTuple

    Convenience driver: run Stage A (`run_stage_a`) then Stage B
    (`run_stage_b`) for a single MIST task. Returns
    `(stage_a, stage_b, paths)`.
    """
    function run_mist_task(cfg; data_root::AbstractString,
                                device_name::AbstractString,
                                task_name::AbstractString,
                                verbose::Bool = false)
        sa = run_stage_a(cfg;
                         data_root = data_root,
                         device_name = device_name,
                         task_name   = task_name,
                         verbose     = verbose)
        sb = run_stage_b(cfg;
                         data_root = data_root,
                         device_name = device_name,
                         task_name   = task_name,
                         stage_a     = sa,
                         verbose     = verbose)
        return (; stage_a = sa, stage_b = sb, paths = sa.paths)
    end

end # module
