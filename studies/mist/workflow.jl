module MISTOrchestrator

    # MIST study workflow. Per CONVENTIONS.md this "powerful" pipeline lives in
    # the study folder and is built on SCQ package primitives (components,
    # solvers, storage, config). It is `include`d locally by the study entry
    # (run.jl / run_mist.ipynb). Promote into src/ only once mature and reused
    # by a second study.
    using QuantumToolbox, LinearAlgebra
    using SCQ   # re-exports Transmon, Resonator, TransmonResonator, Driving,
                # ResonatorWaveguide, MISTStorage, MISTSemiclassical, Floquet,
                # SimulationConfig: expand_sweep, lab_frame_simulation,
                # analyze_floquet_evolution, propagator_bare_mapping,
                # propagator_track_spectrum[_bare], floquet_propagator, task_paths, ...

    export build_physics, max_drive_amp_for_sweep, charge_amp_grid_for_sweep
    export charge_amp_grid_for_point, mist_time_grid
    export compute_floquet_basis, run_projection_sweep, run_mist_task
    export mist_params_hash, floquet_params_hash, floquet_params_hash_grid

    # =====================================================================
    # Projection-reference methods
    # =====================================================================
    # The set of references to compute is taken from `cfg.floquet.reference`
    # (always normalised to a `Vector{String}` by the parser). Each entry
    # must be one of the names handled in `_compute_floquet_for_ng` below
    # (currently `"bare"` and `"adiabatic"`). Adding a new reference is a
    # 2-step process:
    #   1. Allow its name in `SimulationConfig._parse_floquet_reference`.
    #   2. Add a label-update branch in `_compute_floquet_for_ng`.
    # No schema bumps and no changes to the storage layer are required: the
    # floquet/populations/summary HDF5 files key per-reference data by name.

    # =====================================================================
    # Physics struct construction from a cfg returned by `load_mist_config`
    # =====================================================================

    """
        build_physics(cfg) -> NamedTuple

    Materialize physics + numerics structs from a `load_mist_config` config.

    Returns `(qubit_phys, qubit_sim, resonator, coupling, drive, waveguide,
    pulse, has_pulse, photon, has_photon, references)` where `pulse` is a
    `PulseShapeParams` or `nothing`, and `photon` is the
    `(shape, ti, Du, rise, slope)` block of a directly given n(t) or `nothing`.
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
        has_photon = cfg.photon !== nothing
        photon     = cfg.photon
        references = collect(String, cfg.floquet.reference)
        return (; qubit_phys, qubit_sim, resonator, coupling, drive, waveguide,
                  pulse, has_pulse, photon, has_photon, references)
    end

    # Ramp time of each edge (ns): fixed `rise`, or `n_photon / slope` at a fixed rate.
    photon_rise(photon, n_photon::Real) =
        photon.slope === nothing ? photon.rise : float(n_photon) / photon.slope

    """
        square_photon_alpha(photon, n_photon) -> Function

    Field amplitude `alpha(t) = sqrt(n(t))` for a square photon number:
    `n(t) = n_photon` on `photon.ti <= t < photon.ti + photon.Du`, else 0.
    With a ramp `r = photon_rise(photon, n_photon) > 0`, n(t) ramps linearly
    0 -> `n_photon` over `[ti, ti + r]` and back to 0 over `[ti + Du, ti + Du + r]`.
    Real-valued: the transmon only sees `|alpha(t)|` (`A_q = 2 g |alpha|`).
    """
    function square_photon_alpha(photon, n_photon::Real)
        n  = float(n_photon)
        t0 = photon.ti
        t1 = photon.ti + photon.Du
        r  = photon_rise(photon, n_photon)
        function level(t)   # n(t) / n_photon
            t < t0     && return 0.0
            t < t0 + r && return (t - t0) / r
            t < t1     && return 1.0
            t < t1 + r && return 1 - (t - t1) / r
            return 0.0
        end
        return t -> sqrt(n * level(t))
    end

    # Times where a square n(t) has a jump or a kink.
    function square_photon_edges(photon, n_photon::Real)
        r = photon_rise(photon, n_photon)
        return unique([photon.ti, photon.ti + r, photon.ti + photon.Du, photon.ti + photon.Du + r])
    end

    # =====================================================================
    # Time grid
    # =====================================================================

    """
        mist_time_grid(cfg, phys) -> Vector{Float64}

    Sample times `0 : T * period_multiplier : stop_time` with `T = 2pi/omega_d`.
    `stop_time` is the pulse duration with `[pulse]`, else `[time].stop_time`.
    Every sample is a whole number of drive periods (the loader requires an
    integer `period_multiplier`): the propagator Floquet modes are those of
    U(T, 0), so projecting onto them is only valid at t = m T.
    """
    function mist_time_grid(cfg, phys)
        stop_time = phys.has_pulse ? phys.pulse.time : cfg.time.stop_time
        T_period  = 2π / phys.drive.omega_d
        return collect(range(0.0, step = T_period * cfg.time.period_multiplier,
                             stop = float(stop_time)))
    end

    # =====================================================================
    # Per-point intracavity field & maximum drive amplitude
    # =====================================================================

    """
        max_alpha_for_point(phys, point, t_list) -> Float64

    Maximum |alpha(t)| over the simulation window for a single sweep point.

    With a directly given n(t) (`[photon]`) this is `sqrt(point.n_photon)`.
    Otherwise the point's `transmission_amp` overrides `phys.drive.amplitude`.
    In the pulse branch, both `|g>` and `|e>` trajectories (resonator omega
    shifted by `0` / `-2*X_eff`) are evaluated and the larger maximum is
    returned. For a constant drive the maximum is taken over `t_list`, the
    times the projection samples: a detuned drive rings up with an overshoot
    above the steady state (up to 2x in |alpha|), and a short window may end
    before steady state.
    """
    function max_alpha_for_point(phys, point, t_list)
        phys.has_photon && return sqrt(float(point.n_photon))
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
            return maximum(t -> abs(coherent_resonator_field(phys.resonator,
                                                             phys.waveguide,
                                                             drive_pt, t)),
                           t_list)
        end
    end

    """
        max_drive_amp_for_sweep(phys, points, t_list) -> Float64

    Maximum charge-basis drive amplitude `2*g*max_t|alpha(t)|` over the entire
    expanded sweep (option (a) policy: a single grid is used for every n_g).
    `t_list` is the projection time grid (`mist_time_grid`).
    """
    function max_drive_amp_for_sweep(phys, points, t_list)
        max_alpha = 0.0
        for p in points
            max_alpha = max(max_alpha, max_alpha_for_point(phys, p, t_list))
        end
        return photon_to_charge_drive_amp(max_alpha^2, phys.coupling.g)
    end

    # Uniform grid 0 : step : ceil(Amax / step) * step. The projection picks the
    # nearest grid point to A_q(t), so the grid must reach past Amax: stopping
    # at the last step below Amax leaves the top samples up to a whole step
    # away from any grid point. The 1e-9 keeps an Amax that is a multiple of
    # the step (up to rounding) from gaining an extra point.
    function _charge_amp_grid(Amax::Real, step::Real)
        step = float(step)
        Amax <= 0 && return range(0.0, step = step, length = 1)
        return range(0.0, step = step, length = ceil(Int, Amax / step - 1e-9) + 1)
    end

    """
        charge_amp_grid_for_sweep(phys, points, charge_amp_step, t_list) -> AbstractRange

    Uniform grid `0 : charge_amp_step : A`, with `A` the first grid point at
    or above `max_drive_amp`, so every `A_q(t)` is within half a step of a
    grid point. Always starts at 0 (the bare-reference anchor).
    """
    function charge_amp_grid_for_sweep(phys, points, charge_amp_step::Real, t_list)
        return _charge_amp_grid(max_drive_amp_for_sweep(phys, points, t_list),
                                charge_amp_step)
    end

    """
        charge_amp_grid_for_point(phys, point, charge_amp_step, t_list) -> AbstractRange

    Per-point uniform grid sized for that point's `2*g*max_t|alpha(t)|`. Used
    by list-mode `compute_floquet_basis` so each point's `floquet.h5`
    carries only the amp range it actually needs.
    """
    function charge_amp_grid_for_point(phys, point, charge_amp_step::Real, t_list)
        Amax = photon_to_charge_drive_amp(max_alpha_for_point(phys, point, t_list)^2,
                                          phys.coupling.g)
        return _charge_amp_grid(Amax, charge_amp_step)
    end

    # =====================================================================
    # Hashing
    # =====================================================================

    """
        mist_params_hash(cfg) -> String

    Stable 16-hex hash over the **full** physics + numerics + sweep portion
    of `cfg`. Excludes `metadata` (descriptive only). Includes the sorted
    set of `floquet.reference` entries because they govern which
    per-reference sub-arrays the populations/summary artifacts contain.
    Used as the `params_hash` for projection-sweep artifacts
    (`evolution.h5`, `populations.h5`, `summary.h5`).
    """
    function mist_params_hash(cfg)
        return params_hash(
            cfg.qubit, cfg.resonator, cfg.coupling, cfg.drive, cfg.waveguide,
            _floquet_subset_for_hash(cfg), cfg.pulse, cfg.photon, cfg.time, cfg.sweep,
        )
    end

    # Subset of the qubit config that actually influences the Floquet
    # spectrum: Ec, Ej, and the truncation cuts. `n_g` is hashed separately
    # because each per-`n_g` entry overrides it.
    _qubit_floquet_subset(cfg) = (
        Ec = cfg.qubit.physicsParams.Ec,
        Ej = cfg.qubit.physicsParams.Ej,
        simParams = cfg.qubit.simParams,
    )

    # Subset of `cfg.floquet` that influences the eigenbasis itself plus
    # the realised set of projection references. The references are sorted
    # so that `["bare", "adiabatic"]` and `["adiabatic", "bare"]` produce
    # the same hash, but switching from `["adiabatic"]` to `["adiabatic",
    # "bare"]` does invalidate the cache (the new run actually computes
    # additional reference data).
    _floquet_subset_for_hash(cfg) = (
        method           = cfg.floquet.method,
        charge_amp_step  = cfg.floquet.charge_amp_step,
        M_replicas       = hasproperty(cfg.floquet, :M_replicas)  ? cfg.floquet.M_replicas  : nothing,
        n_steps          = hasproperty(cfg.floquet, :n_steps)     ? cfg.floquet.n_steps     : nothing,
        references       = sort(collect(String, cfg.floquet.reference)),
    )

    """
        floquet_params_hash(cfg, n_g, amp_grid) -> String

    Narrow hash for a **single per-`n_g`** Floquet artifact (list-mode
    per-point file). Depends only on:
      - qubit `Ec`, `Ej`, and `simParams` truncations
      - `drive.omega_d`
      - the Floquet subset of `floquet` (method / charge_amp_step /
        M_replicas / n_steps, plus the sorted set of `reference` names)
      - the `n_g` value
      - the realized `amp_grid`

    Independent of pulse, time grid and dispersive shift, except through
    `amp_grid`. The reference set IS hashed: `floquet.h5` stores label tracks
    only for the references it was computed with, so adding one must
    recompute (reordering the list does not).
    """
    function floquet_params_hash(cfg, n_g, amp_grid)
        return params_hash(
            _qubit_floquet_subset(cfg),
            cfg.drive.physicsParams.omega_d,
            _floquet_subset_for_hash(cfg),
            float(n_g),
            collect(amp_grid),
        )
    end

    """
        floquet_params_hash_grid(cfg, n_gs, amp_grid) -> String

    Narrow hash for the **grid-mode shared** `floquet.h5` artifact. Same
    inputs as `floquet_params_hash`, but with the sorted vector of unique
    `n_g` values that the file covers.
    """
    function floquet_params_hash_grid(cfg, n_gs::AbstractVector, amp_grid)
        return params_hash(
            _qubit_floquet_subset(cfg),
            cfg.drive.physicsParams.omega_d,
            _floquet_subset_for_hash(cfg),
            sort(unique(float.(n_gs))),
            collect(amp_grid),
        )
    end

    # =====================================================================
    # Floquet basis: per-n_g Floquet spectrum + tracked modes
    # =====================================================================

    """
        compute_floquet_basis(cfg; data_root, device_name, task_name, verbose=false)
            -> NamedTuple

    Compute (or reuse) the Floquet-basis artifacts for a MIST task — the
    per-`n_g` Floquet spectrum and tracked modes that the projection sweep
    later consumes.

    File layout depends on `cfg.sweep.mode`:
      - `"grid"`: single `<task>/grid/floquet.h5` covering all unique `n_g` on a
        shared `charge_amp_grid` sized for the sweep maximum.
      - `"list"`: one `<list_root>/point_NNN_*/floquet.h5` per point, each
        with its own per-point `charge_amp_grid`. Editing or appending list
        entries therefore only invalidates the affected files.

    Each artifact's `params_hash` attribute is the **narrow**
    `floquet_params_hash(_grid)` value — independent of pulse / time grid /
    dispersive shift, so projection-sweep-only edits don't invalidate the
    Floquet basis.

    `floquet.method` must be `"propagator"` (the unified API does not return
    `tracked_modes` for Shirley, which the projection sweep needs).

    Returns:
      `(paths, mode, points, point_data, params_hash, decisions)` where
      `point_data` maps `ng_idx` (grid) or `point_idx` (list) →
      `(n_g, amp_grid, mapping, refs)`. `refs` is a
      `Dict{String, NamedTuple}` keyed by reference name (one entry per
      element of `cfg.floquet.reference`),
      each entry carrying `(eigenvals, tracked_modes, final_mapping)`.
      `params_hash` is the **broad** `mist_params_hash(cfg)`, supplied for
      the downstream projection-sweep artifacts.
    """
    function compute_floquet_basis(cfg; data_root::AbstractString,
                                        device_name::AbstractString,
                                        task_name::AbstractString,
                                        verbose::Bool = false)
        cfg.floquet.method == "propagator" ||
            error("compute_floquet_basis: only floquet.method = \"propagator\" is " *
                  "supported (got \"$(cfg.floquet.method)\"). The Shirley path of the " *
                  "unified API does not return tracked_modes, which the projection " *
                  "sweep needs.")

        phys   = build_physics(cfg)
        points = expand_sweep(cfg.sweep)
        paths  = task_paths(data_root, device_name, task_name)
        broad_phash = mist_params_hash(cfg)
        t_list = mist_time_grid(cfg, phys)   # sizes the amp grid (constant drive)

        if cfg.sweep.mode == "grid"
            return _compute_floquet_basis_grid(cfg, phys, points, paths, broad_phash,
                                               t_list; device_name, task_name, verbose)
        else
            return _compute_floquet_basis_list(cfg, phys, points, paths, broad_phash,
                                               t_list; device_name, task_name, verbose)
        end
    end

    # ---- Compute the per-n_g Floquet spectrum for a single Hamiltonian ----
    #
    # At every amp we run `floquet_propagator` once and use the same
    # eigenbasis to build a label track for every reference listed in
    # `cfg.floquet.reference`. The raw eigenvals / eigenvectors and the full set of
    # label dicts are returned, so the persisted `floquet.h5` is independent
    # of the projection reference and `_select_reference` reconstructs the
    # chosen tracked modes downstream.
    function _compute_floquet_for_ng(cfg, phys, ng, amp_grid; verbose)
        qphys = TransmonPhyParams(Ec = phys.qubit_phys.Ec,
                                  Ej = phys.qubit_phys.Ej,
                                  ng = ng)
        H, n_charge, _ = build_transmon_hamiltonian(qphys, phys.qubit_sim)

        mapping, _, _, _, ψ_bare =
            propagator_bare_mapping(H, n_charge, phys.drive.omega_d;
                                    verbose = false)

        amps      = collect(amp_grid)
        n_amp     = length(amps)
        n_states  = size(H, 1)
        n_modes   = length(mapping)

        raw_eigenvals = Array{Float64}(undef, n_amp, n_states)
        raw_modes     = Array{ComplexF64}(undef, n_amp, n_states, n_states)
        labels        = Dict(ref => Array{Int}(undef, n_amp, n_modes)
                             for ref in phys.references)
        final_mapping = Dict{String, Vector{Int}}()

        # Fixed bare reference vectors (used by reference "bare").
        ψ_ref_bare = [ψ_bare[mapping[k]] for k in 1:n_modes]
        # Per-mode running label for reference "adiabatic" (its previous-step
        # eigvec index). Other refs that need per-step state can carry their
        # own scratch.
        cur_adi = copy(mapping)
        ψ_prev  = nothing

        verbose && println("    tracking $n_modes modes over $n_amp amps ",
                           "(references: ", join(phys.references, ", "),
                           "; single eigensolve per amp)")

        for (i, amp) in enumerate(amps)
            λ, ψ, _ = floquet_propagator(H, n_charge, phys.drive.omega_d, amp;
                                         verbose = false)
            @views raw_eigenvals[i, :] .= real.(λ)
            for j in 1:n_states
                @views raw_modes[i, j, :] .= ψ[j].data
            end

            for ref in phys.references
                if ref == "bare"
                    # Max overlap with fixed bare states.
                    for k in 1:n_modes
                        bestj, bestov = 1, 0.0
                        rv = ψ_ref_bare[k].data
                        for j in 1:n_states
                            ov = abs2(dot(rv, ψ[j].data))
                            if ov > bestov; bestov = ov; bestj = j; end
                        end
                        labels[ref][i, k] = bestj
                    end
                elseif ref == "adiabatic"
                    if i == 1
                        for k in 1:n_modes
                            labels[ref][1, k] = mapping[k]
                        end
                        cur_adi .= mapping
                    else
                        for k in 1:n_modes
                            prev = ψ_prev[cur_adi[k]].data
                            bestj, bestov = cur_adi[k], 0.0
                            for j in 1:n_states
                                ov = abs2(dot(prev, ψ[j].data))
                                if ov > bestov; bestov = ov; bestj = j; end
                            end
                            labels[ref][i, k] = bestj
                            cur_adi[k] = bestj
                        end
                    end
                else
                    error("_compute_floquet_for_ng: unknown reference \"$ref\" — " *
                          "add a branch here when adding a new projection reference")
                end
            end

            ψ_prev = ψ
        end

        for ref in phys.references
            final_mapping[ref] = collect(@view labels[ref][end, :])
        end

        return (; H, n_charge, mapping,
                  raw_eigenvals, raw_modes,
                  labels, final_mapping)
    end

    # Reconstruct (eigenvals, tracked_modes, final_mapping) for a single
    # reference from a `_compute_floquet_for_ng` result or a re-read
    # floquet.h5 entry. Both shapes carry `raw_modes`, `raw_eigenvals`,
    # `labels::Dict{String,Matrix{Int}}`, `final_mapping::Dict{String,Vector{Int}}`.
    function _select_reference(r, reference::AbstractString)
        haskey(r.labels, reference) ||
            error("floquet result missing reference \"$reference\" " *
                  "(available: $(collect(keys(r.labels))))")
        labels = r.labels[reference]
        final  = r.final_mapping[reference]
        n_amp, n_modes = size(labels)
        eigenvals     = Matrix{Float64}(undef, n_amp, n_modes)
        tracked_modes = Vector{Vector{Any}}(undef, n_amp)
        for i in 1:n_amp
            row = Vector{Any}(undef, n_modes)
            for k in 1:n_modes
                j = labels[i, k]
                eigenvals[i, k] = r.raw_eigenvals[i, j]
                row[k] = Qobj(ComplexF64.(@view r.raw_modes[i, j, :]))
            end
            tracked_modes[i] = row
        end
        return (; eigenvals, tracked_modes, final_mapping = collect(Int, final))
    end

    # Build the per-reference dict carried in point_data: one entry per
    # reference in `references`, value is the NamedTuple from `_select_reference`.
    function _build_refs_dict(r, references)
        Dict{String, NamedTuple}(
            ref => _select_reference(r, ref) for ref in references)
    end

    # Amp grid to pair with the modes of a kept floquet.h5 (cache hit, or a hash
    # mismatch kept under "skip"/"ask"): the grid stored beside those modes,
    # never the one this run would build. They differ when the step, the sweep
    # or the grid rule changed, and a mismatched pair either indexes past the
    # stored modes or projects onto the wrong amplitude without an error.
    function _cached_amp_grid(path, data, wanted)
        stored = collect(Float64, data.charge_amp_grid)
        if stored != collect(Float64, wanted)
            @warn("kept floquet.h5 was computed on a different amp grid; projecting " *
                  "onto its stored grid (samples above its top use its last point). " *
                  "Rerun with overwrite_policy = \"force\" to rebuild it.",
                  path, n_stored = length(stored), top_stored = last(stored),
                  n_wanted = length(wanted), top_wanted = last(wanted))
        end
        return stored
    end

    # ---- Grid mode: one shared floquet.h5 ---------------------------------
    function _compute_floquet_basis_grid(cfg, phys, points, paths, broad_phash, t_list;
                                         device_name, task_name, verbose)
        amp_grid = charge_amp_grid_for_sweep(phys, points, cfg.floquet.charge_amp_step,
                                             t_list)
        max_drive_amp = isempty(amp_grid) ? 0.0 : last(amp_grid)
        unique_ngs = _unique_ngs(points)
        narrow_phash = floquet_params_hash_grid(cfg,
                                                [ng for (_, ng) in unique_ngs],
                                                amp_grid)

        verbose && println("[floquet/grid] charge_amp_grid: 0 .. ",
                           round(max_drive_amp; sigdigits = 6),
                           " (step = ", cfg.floquet.charge_amp_step,
                           ", n_amp = ", length(amp_grid), ")")

        decisions = overwrite_preflight!(
            [(paths.floquet_h5, narrow_phash)],
            cfg.sweep.overwrite_policy,
        )
        action = decisions[paths.floquet_h5]

        point_data = Dict{Int, NamedTuple}()  # keyed by ng_idx

        if action == :skip && isfile(paths.floquet_h5)
            verbose && println("[floquet/grid] cache hit: ", paths.floquet_h5)
            data = read_floquet(paths.floquet_h5)
            stored_grid = _cached_amp_grid(paths.floquet_h5, data, amp_grid)
            for entry in data.per_ng
                # Reconstruct tracked modes for every registered reference
                # from the raw eigenbasis + per-reference label matrices.
                # H/n_charge are not persisted — rebuild on demand in the
                # projection sweep.
                point_data[entry.ng_idx] = (
                    n_g      = entry.n_g,
                    amp_grid = stored_grid,
                    mapping  = entry.mapping,
                    refs     = _build_refs_dict(entry, phys.references),
                )
            end
            return (; paths, mode = "grid", points, point_data,
                      params_hash = broad_phash,
                      decisions = Dict(paths.floquet_h5 => :skip))
        end

        # Parallelise across unique n_g. Each task writes only its own slot,
        # so no locking is needed; the single floquet.h5 write happens after
        # the loop. We drop BLAS threads to 1 while threading to avoid
        # oversubscription (eigensolves inside `_compute_floquet_for_ng` call
        # multi-threaded BLAS by default).
        N = length(unique_ngs)
        per_ng = Vector{NamedTuple}(undef, N)
        nthreads = Threads.nthreads()
        use_threads = nthreads > 1 && N > 1
        if use_threads
            verbose && println("[floquet/grid] threading over $N n_g values on ",
                               "$nthreads threads")
            blas_prev = BLAS.get_num_threads()
            BLAS.set_num_threads(1)
            try
                Threads.@threads :static for k in 1:N
                    ng_idx, ng = unique_ngs[k]
                    verbose && println("[floquet/grid] (tid $(Threads.threadid())) ",
                                       "n_g = $ng (ng_idx = $ng_idx)")
                    r = _compute_floquet_for_ng(cfg, phys, ng, amp_grid;
                                                verbose = false)
                    per_ng[k] = (
                        n_g           = ng,
                        ng_idx        = ng_idx,
                        raw_eigenvals = r.raw_eigenvals,
                        raw_modes     = r.raw_modes,
                        mapping       = r.mapping,
                        labels        = r.labels,
                        final_mapping = r.final_mapping,
                    )
                end
            finally
                BLAS.set_num_threads(blas_prev)
            end
            for k in 1:N
                e = per_ng[k]
                point_data[e.ng_idx] = (
                    n_g      = e.n_g,
                    amp_grid = collect(amp_grid),
                    mapping  = e.mapping,
                    refs     = _build_refs_dict(e, phys.references),
                )
            end
        else
            for k in 1:N
                ng_idx, ng = unique_ngs[k]
                verbose && println("[floquet/grid] n_g = $ng (ng_idx = $ng_idx)")
                r = _compute_floquet_for_ng(cfg, phys, ng, amp_grid; verbose)
                per_ng[k] = (
                    n_g           = ng,
                    ng_idx        = ng_idx,
                    raw_eigenvals = r.raw_eigenvals,
                    raw_modes     = r.raw_modes,
                    mapping       = r.mapping,
                    labels        = r.labels,
                    final_mapping = r.final_mapping,
                )
                point_data[ng_idx] = (
                    n_g      = ng,
                    amp_grid = collect(amp_grid),
                    mapping  = r.mapping,
                    refs     = _build_refs_dict(r, phys.references),
                )
            end
        end

        write_floquet(paths.floquet_h5;
                      params_hash     = narrow_phash,
                      omega_d         = phys.drive.omega_d,
                      method          = cfg.floquet.method,
                      charge_amp_grid = amp_grid,
                      per_ng          = per_ng)

        write_meta(paths.meta;
                   experiment_name = cfg.metadata === nothing ? task_name :
                                     get(cfg.metadata, :experiment_name, task_name),
                   device_name     = device_name,
                   task_name       = task_name,
                   phase           = "floquet_basis",
                   sweep_mode      = "grid",
                   params_hash     = broad_phash,
                   floquet_hash    = narrow_phash,
                   omega_d         = phys.drive.omega_d,
                   max_drive_amp   = max_drive_amp,
                   n_amp           = length(amp_grid),
                   n_ng            = length(per_ng),
                   floquet         = cfg.floquet)

        verbose && println("[floquet/grid] wrote ", paths.floquet_h5)
        return (; paths, mode = "grid", points, point_data,
                  params_hash = broad_phash,
                  decisions = Dict(paths.floquet_h5 => :write))
    end

    # ---- List mode: one floquet.h5 per point ------------------------------
    function _compute_floquet_basis_list(cfg, phys, points, paths, broad_phash, t_list;
                                         device_name, task_name, verbose)
        # Per-point amp grids and narrow hashes.
        amp_grids   = Dict{Int, Any}()
        narrow_hash = Dict{Int, String}()
        candidates  = Tuple{String, Union{String, Nothing}}[]
        for p in points
            g = charge_amp_grid_for_point(phys, p, cfg.floquet.charge_amp_step, t_list)
            amp_grids[p.point_idx] = g
            h = floquet_params_hash(cfg, p.n_g, g)
            narrow_hash[p.point_idx] = h
            push!(candidates, (point_paths(paths, p).floquet, h))
        end
        decisions = overwrite_preflight!(candidates, cfg.sweep.overwrite_policy)

        point_data = Dict{Int, NamedTuple}()  # keyed by point_idx

        for (k, p) in enumerate(points)
            pp     = point_paths(paths, p)
            f_path = pp.floquet
            g      = amp_grids[p.point_idx]
            h      = narrow_hash[p.point_idx]
            action = decisions[f_path]

            if action == :skip && isfile(f_path)
                verbose && println("[floquet/list] $k/$(length(points)): cache hit ($f_path)")
                data = read_floquet(f_path)
                e = first(data.per_ng)
                point_data[p.point_idx] = (
                    n_g      = e.n_g,
                    amp_grid = _cached_amp_grid(f_path, data, g),
                    mapping  = e.mapping,
                    refs     = _build_refs_dict(e, phys.references),
                )
                continue
            end

            verbose && println("[floquet/list] $k/$(length(points)): n_g = $(p.n_g), ",
                               "amp_grid 0 .. ", round(last(g); sigdigits = 6),
                               " (n_amp = $(length(g)))")
            r = _compute_floquet_for_ng(cfg, phys, p.n_g, g; verbose = false)

            mkpath(pp.point_root)
            write_floquet(f_path;
                          params_hash     = h,
                          omega_d         = phys.drive.omega_d,
                          method          = cfg.floquet.method,
                          charge_amp_grid = g,
                          per_ng          = [(
                              n_g           = float(p.n_g),
                              ng_idx        = 1,
                              raw_eigenvals = r.raw_eigenvals,
                              raw_modes     = r.raw_modes,
                              mapping       = r.mapping,
                              labels        = r.labels,
                              final_mapping = r.final_mapping,
                          )])

            point_data[p.point_idx] = (
                n_g      = float(p.n_g),
                amp_grid = collect(g),
                mapping  = r.mapping,
                refs     = _build_refs_dict(r, phys.references),
            )
        end

        # One sidecar meta.json at the task root summarising the list run.
        write_meta(paths.meta;
                   experiment_name = cfg.metadata === nothing ? task_name :
                                     get(cfg.metadata, :experiment_name, task_name),
                   device_name     = device_name,
                   task_name       = task_name,
                   phase           = "floquet_basis",
                   sweep_mode      = "list",
                   params_hash     = broad_phash,
                   omega_d         = phys.drive.omega_d,
                   n_points        = length(points),
                   floquet         = cfg.floquet)

        return (; paths, mode = "list", points, point_data,
                  params_hash = broad_phash, decisions)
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

    # Tracked-modes from `compute_floquet_basis` may be either a `Vector{Vector{Qobj}}`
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
    # Projection sweep: per-point sesolve + Floquet projection + summary
    # =====================================================================

    """
        run_projection_sweep(cfg; data_root, device_name, task_name,
                              floquet_basis, verbose=false) -> NamedTuple

    For every expanded sweep point, run the lab-frame sesolve under the
    point's `transmission_amp` or `n_photon`, project onto the per-`n_g`
    Floquet modes carried by `floquet_basis` (the result of
    `compute_floquet_basis`), and persist the per-point and (in grid mode)
    summary artifacts.

    Initial states are the bare basis states `|0>` and `|1>` of the transmon
    Hamiltonian, stored under `init_00` / `init_01`.

    In the pulse branch the |g>/|e> trajectories use a resonator detuned by
    `0` / `-2*X_eff` (dispersive readout convention); in the constant branch
    a single `coherent_resonator_field` is used for both inits. In the
    photon branch both inits share the square n(t) of `[photon]`, and the
    solver is told to stop at its edges (and ramp kinks).

    Returns:
      `(paths, points, t_list, decisions)` — `decisions[path]` is `:write`
      or `:skip` for each candidate artifact.
    """
    function run_projection_sweep(cfg; data_root::AbstractString,
                                       device_name::AbstractString,
                                       task_name::AbstractString,
                                       floquet_basis,
                                       verbose::Bool = false)
        phys   = build_physics(cfg)
        points = expand_sweep(cfg.sweep)
        paths  = task_paths(data_root, device_name, task_name)
        phash  = floquet_basis.params_hash    # broad mist_params_hash(cfg)
        point_data = floquet_basis.point_data
        mode = floquet_basis.mode

        # Time grid (whole drive periods; see mist_time_grid).
        use_pulse = phys.has_pulse
        stop_time = use_pulse ? phys.pulse.time : cfg.time.stop_time
        t_list    = mist_time_grid(cfg, phys)
        n_t = length(t_list)

        # Edges of a square n(t) (jumps, or ramp kinks): make the ODE solver
        # stop on them instead of stepping across them.
        drive_edges(p) = phys.has_photon ?
            filter(t -> 0 < t < stop_time, square_photon_edges(phys.photon, p.n_photon)) :
            Float64[]

        # Lookup: point -> (amp_grid, tracked_modes, H, n_charge). H/n_charge
        # are not persisted by the Floquet basis, so rebuild once per unique
        # n_g here. Pre-populated below so it can be read concurrently from
        # the threaded sweep loop without locking.
        _key(p) = mode == "grid" ? p.ng_idx : p.point_idx
        H_by_ng = Dict{Float64, NamedTuple}()
        function _build_ham(ng)
            qphys = TransmonPhyParams(Ec = phys.qubit_phys.Ec,
                                      Ej = phys.qubit_phys.Ej,
                                      ng = ng)
            H, n_charge, _ = build_transmon_hamiltonian(qphys, phys.qubit_sim)
            (H = H, n_charge = n_charge)
        end
        _ham_for(ng) = H_by_ng[float(ng)]
        for entry in values(point_data)
            ng = float(entry.n_g)
            haskey(H_by_ng, ng) || (H_by_ng[ng] = _build_ham(ng))
        end

        # Probe shape from any entry.
        sample_entry = first(values(point_data))
        sample_ref   = first(phys.references)
        sample_modes = _normalize_tracked_modes(sample_entry.refs[sample_ref].tracked_modes)
        sample_H     = _ham_for(sample_entry.n_g).H
        n_states = size(sample_H, 1)
        n_modes  = length(sample_modes[1])

        # Initial states: transmon eigenstates |0>, |1> of each n_g's H. In the
        # energy basis H is diagonal and these are basis(n, 0/1). In the charge
        # basis (n_energy_cut = nothing, settable from code only: the TOML
        # default is 10) basis(n, i) is a charge state, so diagonalise.
        inits_idx = [0, 1]
        function _bare_inits(H)
            isdiag(H.data) && return Dict(i => basis(n_states, i) for i in inits_idx)
            _, ψ = eigenstates(H)
            return Dict(i => ψ[i + 1] for i in inits_idx)
        end
        ψ_init_by_ng = Dict(ng => _bare_inits(h.H) for (ng, h) in H_by_ng)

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
            verbose && println("[sweep] cache hit on grid summary: ",
                               paths.grid_summary_h5)
            return (; paths, points, t_list, decisions)
        end

        # ---- Pre-allocate grid summary buffers -----------------------------
        level_key = cfg.sweep.level_key   # :transmission_amp or :n_photon
        local n_g_axis, level_axis, grid_pops, grid_nbar
        if cfg.sweep.mode == "grid"
            n_g_axis   = sort!(unique([p.n_g for p in points]))
            level_axis = sort!(unique([getproperty(p, level_key) for p in points]))
            n_ng  = length(n_g_axis); n_amp = length(level_axis)
            # grid_pops[init_idx][reference] :: (n_ng, n_amp, n_t, n_modes)
            grid_pops = Dict(i => Dict(ref => zeros(Float64, n_ng, n_amp, n_t, n_modes)
                                       for ref in phys.references)
                             for i in inits_idx)
            grid_nbar = Dict(i => zeros(Float64, n_ng, n_amp, n_t)
                             for i in inits_idx)
        end

        # ---- Main sweep ----------------------------------------------------
        # Per-point work, factored out so we can call it from a serial or
        # threaded loop. All HDF5 writes go through `io_lock` because HDF5.jl
        # is not thread-safe even across separate files.
        io_lock = ReentrantLock()
        function _run_point(k, p)
            # In list mode, we can skip the point only when both per-point
            # files are valid cache hits. In grid mode we always recompute
            # because the summary needs every point.
            if cfg.sweep.mode == "list"
                pp = point_paths(paths, p)
                if decisions[pp.evolution] == :skip && decisions[pp.populations] == :skip
                    verbose && println("[sweep] $k/$(length(points)): cache hit, skipping point")
                    return
                end
            end

            verbose && println("[sweep] $k/$(length(points)): n_g=$(p.n_g)",
                               ", $level_key=$(getproperty(p, level_key))")

            # Per-point alpha trajectories: given n(t), or solved from the drive.
            local alpha_g, alpha_e
            if phys.has_photon
                alpha_g = square_photon_alpha(phys.photon, p.n_photon)
                alpha_e = alpha_g
            elseif use_pulse
                drive_pt = DrivingPhyParams(omega_d   = phys.drive.omega_d,
                                            amplitude = p.transmission_amp)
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
                drive_pt = DrivingPhyParams(omega_d   = phys.drive.omega_d,
                                            amplitude = p.transmission_amp)
                f = t -> coherent_resonator_field(phys.resonator, phys.waveguide,
                                                  drive_pt, t)
                alpha_g = f
                alpha_e = f
            end
            alpha_for = Dict(0 => alpha_g, 1 => alpha_e)

            # Per-point Floquet-basis entry: amp_grid + tracked modes for every
            # reference at this n_g.
            entry      = point_data[_key(p)]
            point_amps = entry.amp_grid
            modes_by_ref = Dict{String, Any}(
                ref => _normalize_tracked_modes(entry.refs[ref].tracked_modes)
                for ref in phys.references)
            Hc         = _ham_for(entry.n_g)
            ψ_init     = ψ_init_by_ng[float(entry.n_g)]

            # Per-init solve + projection for every registered reference.
            # The sesolve is reference-independent, so it runs once per init
            # and `analyze_floquet_evolution` is called per reference using
            # that reference's tracked modes.
            states_per_init = Dict{Int, Any}()
            pops_per_init   = Dict{Int, Dict{String, Matrix{Float64}}}()
            n_bar_per_init  = Dict{Int, Vector{Float64}}()
            for i in inits_idx
                α   = alpha_for[i]
                A_q = t -> 2 * phys.coupling.g * abs(α(t))
                sol = lab_frame_simulation(Hc.H, Hc.n_charge, ψ_init[i],
                                           t_list, phys.drive.omega_d, A_q;
                                           tstops = drive_edges(p))
                pops_by_ref = Dict{String, Matrix{Float64}}()
                for ref in phys.references
                    pops_by_ref[ref] = analyze_floquet_evolution(
                        sol, modes_by_ref[ref], point_amps, A_q)
                end
                states_per_init[i] = sol.states
                pops_per_init[i]   = pops_by_ref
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
                    lock(io_lock) do
                        write_evolution(ev_path;
                            params_hash = phash, point = p,
                            omega_d = phys.drive.omega_d, times = t_list,
                            inits   = inits_states,
                            n_bar_g = n_bar_per_init[0], n_bar_e = n_bar_per_init[1],
                            alpha_g = alpha_g_vec,       alpha_e = alpha_e_vec)
                    end
                end
                # Accumulate into summary buffers. Each point writes a
                # disjoint (ng_idx, amp_idx) slice, so this is race-free.
                for i in inits_idx
                    for ref in phys.references
                        grid_pops[i][ref][p.ng_idx, p.amp_idx, :, :] =
                            pops_per_init[i][ref]
                    end
                    grid_nbar[i][p.ng_idx, p.amp_idx, :] = n_bar_per_init[i]
                end
            else  # list
                pp = point_paths(paths, p)
                if decisions[pp.evolution] == :write
                    lock(io_lock) do
                        write_evolution(pp.evolution;
                            params_hash = phash, point = p,
                            omega_d = phys.drive.omega_d, times = t_list,
                            inits   = inits_states,
                            n_bar_g = n_bar_per_init[0], n_bar_e = n_bar_per_init[1],
                            alpha_g = alpha_g_vec,       alpha_e = alpha_e_vec)
                    end
                end
                if decisions[pp.populations] == :write
                    lock(io_lock) do
                        write_populations(pp.populations;
                            params_hash = phash, point = p, times = t_list,
                            inits   = inits_pops,
                            n_bar_g = n_bar_per_init[0], n_bar_e = n_bar_per_init[1])
                    end
                end
            end
            return
        end

        nthreads = Threads.nthreads()
        use_threads = nthreads > 1 && length(points) > 1
        if use_threads
            verbose && println("[sweep] threading over $(length(points)) points on ",
                               "$nthreads threads")
            blas_prev = BLAS.get_num_threads()
            BLAS.set_num_threads(1)
            try
                Threads.@threads :static for k in 1:length(points)
                    _run_point(k, points[k])
                end
            finally
                BLAS.set_num_threads(blas_prev)
            end
        else
            for (k, p) in enumerate(points)
                _run_point(k, p)
            end
        end

        # ---- Grid summary write --------------------------------------------
        if cfg.sweep.mode == "grid" && decisions[paths.grid_summary_h5] == :write
            write_grid_summary(paths.grid_summary_h5;
                params_hash = phash, omega_d = phys.drive.omega_d,
                n_g_axis = n_g_axis,
                level_key = level_key, level_axis = level_axis,
                times = t_list,
                pops_by_init  = grid_pops,
                n_bar_by_init = grid_nbar)
            verbose && println("[sweep] wrote ", paths.grid_summary_h5)
        end

        return (; paths, points, t_list, decisions)
    end

    # =====================================================================
    # Top-level driver: Floquet basis then projection sweep
    # =====================================================================

    """
        run_mist_task(cfg; data_root, device_name, task_name, verbose=false)
            -> NamedTuple

    Convenience driver: build the Floquet basis (`compute_floquet_basis`)
    then run the projection sweep (`run_projection_sweep`) for a single
    MIST task. Returns `(floquet_basis, sweep_result, paths)`.
    """
    function run_mist_task(cfg; data_root::AbstractString,
                                device_name::AbstractString,
                                task_name::AbstractString,
                                verbose::Bool = false)
        fb = compute_floquet_basis(cfg;
                                   data_root   = data_root,
                                   device_name = device_name,
                                   task_name   = task_name,
                                   verbose     = verbose)
        sw = run_projection_sweep(cfg;
                                  data_root     = data_root,
                                  device_name   = device_name,
                                  task_name     = task_name,
                                  floquet_basis = fb,
                                  verbose       = verbose)
        return (; floquet_basis = fb, sweep_result = sw, paths = fb.paths)
    end

end # module
