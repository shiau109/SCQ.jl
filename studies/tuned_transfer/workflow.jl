# studies/tuned_transfer -- study workflow (compute). See ../../CONVENTIONS.md.
#
# Open-system dynamics of a qubit+resonator network with CONSTANT (always-on)
# exchange couplings and TIME-DEPENDENT per-qubit eigenfrequencies. The inverse
# of switched_transfer (constant frequencies + switched couplings): here the
# couplings sit in the static drift H0 and each qubit's frequency omega_i(t) is
# added as a deviation-from-idle term on its number operator, so tuning two
# coupled qubits into resonance drives a vacuum-Rabi swap while detuned (parked)
# qubits stay frozen.
#
# Two config-selectable modes (cfg.frequency.mode):
#   "step" -- piecewise-constant windows (qubit, t_on, t_off, omega): stepped
#             frequency, the faithful inverse of switched box couplings.
#   "sine" -- omega_i(t) = omega_i0 + A cos(omega_m t + phi): parametric modulation.
#
# Generic graph builder (mirrors switched_transfer): walk the device's elements
# + auto-collected constant couplings and assemble H(t), psi0, c_ops, e_ops -- so
# the same code handles the example 3Q+1R star and any other topology. All
# couplings are exchange: g (b_i' b_j + b_i b_j'). Frequencies/rates are angular
# (rad/ns); no 2pi conversion.

module TunedTransferStudy

    using SCQ, QuantumToolbox
    export build_tuned_system, run_tuned_transfer, run_tuned_transfer_sweep

    """
        build_tuned_system(cfg) -> NamedTuple

    `cfg` from `load_tuned_dynamics_config`. Returns
    `(; H, psi0, c_ops, e_ops, labels, kinds, tlist, freq_labels, freq_traces, mode)`:

    - `H`           : `QobjEvo` -- static `sum_i omega_i0 n_i + sum_c g_c (b_i' b_j + b_i b_j')`
                      plus, per tuned qubit, a deviation term `(omega_i(t) - omega_i0) n_i`
    - `psi0`        : product state, qubits named in `cfg.initial.excited` set to |e>
    - `c_ops`       : `sqrt(rate)*b` for every element with positive loss
                      (qubit `gamma`, resonator `kappa_i`)
    - `e_ops`       : number operator of every element (qubit |e> population / photon n)
    - `labels`      : element names, aligned with `e_ops`
    - `kinds`       : element kind ("qubit"/"resonator"), aligned with `labels`
    - `freq_labels` : qubit names, aligned with `freq_traces` rows
    - `freq_traces` : `(n_qubits x n_times)` matrix of omega_i(t) sampled on `tlist`
                      (idle + deviation; angular rad/ns), for plotting the schedule
    - `mode`        : "step" or "sine"

    Element order is qubits (in `cfg` order) then the resonator. A qubit is
    definitionally 2-level (dim 2); the resonator keeps a task-tunable Fock dim.
    """
    function build_tuned_system(cfg)
        # --- ordered elements: qubits then resonator (same as switched_transfer) ---
        elems = NamedTuple[]
        for q in cfg.qubits
            phys = QubitPhyParams(; q.comp.physicsParams...)
            push!(elems, (; name = q.name, kind = :qubit, dim = 2, omega = phys.omega, loss = phys.gamma))
        end
        let r = cfg.resonator
            phys = ResonatorPhyParams(; r.comp.physicsParams...)
            dim  = r.comp.simParams === nothing ? 5 : Int(get(r.comp.simParams, :dim, 5))
            push!(elems, (; name = r.name, kind = :resonator, dim, omega = phys.omega, loss = phys.kappa_i))
        end

        n    = length(elems)
        dims = [e.dim for e in elems]
        idx  = Dict(elems[p].name => p for p in 1:n)

        embed(op, p) = tensor((i == p ? op : qeye(dims[i]) for i in 1:n)...)
        b   = [embed(destroy(dims[p]), p) for p in 1:n]
        num = [b[p]' * b[p] for p in 1:n]

        # --- static part: idle element energies + CONSTANT couplings (the inversion) ---
        # (switched_transfer keeps only the energies here and box-gates the couplings;
        #  we keep the couplings static and time-modulate the qubit energies below.)
        H0 = sum(elems[p].omega * num[p] for p in 1:n)
        for c in cfg.couplings
            i = idx[Symbol(c.entry.target_1)]
            j = idx[Symbol(c.entry.target_2)]
            H0 += Float64(c.entry.physicsParams.g) * exchange_coupling_op(b[i], b[j])
        end

        # --- time-dependent per-qubit frequency deviations as QobjEvo pairs ---
        # Only qubits with an entry in the active mode get a term; the deviation
        # omega_i(t) - omega_i0 keeps the idle energy in H0 (parametric_2Q1C form),
        # so parked qubits and the resonator stay pure static terms.
        nq    = length(cfg.qubits)
        devs  = Vector{Any}(nothing, nq)   # per-qubit deviation closure (or nothing)
        pairs = Tuple[]
        for k in 1:nq
            name = cfg.qubits[k].name
            p    = idx[name]
            w0   = elems[p].omega
            coef = nothing
            if cfg.frequency.mode == "step"
                wins = [w for w in cfg.frequency.step if w.qubit == name]
                isempty(wins) && continue
                coef = let wins = wins, w0 = w0
                    (_p, t) -> begin
                        for w in wins
                            (w.t_on <= t < w.t_off) && return w.omega - w0
                        end
                        return 0.0
                    end
                end
            else # sine
                ents = [s for s in cfg.frequency.sine if s.qubit == name]
                isempty(ents) && continue
                coef = let ents = ents
                    (_p, t) -> sum(e.A * cos(e.omega_m * t + e.phi) for e in ents)
                end
            end
            devs[k] = coef
            push!(pairs, (num[p], coef))
        end
        H = isempty(pairs) ? H0 : QobjEvo((H0, pairs...))

        # --- collapse operators (open system) ---
        c_ops = [sqrt(elems[p].loss) * b[p] for p in 1:n if elems[p].loss > 0]

        # --- initial product state ---
        excited = Set(Symbol.(cfg.initial.excited))
        psi0 = tensor((fock(dims[p], (elems[p].name in excited) ? 1 : 0) for p in 1:n)...)

        # --- observables: population / photon number of every element ---
        e_ops  = num
        labels = [String(elems[p].name) for p in 1:n]
        kinds  = [String(elems[p].kind) for p in 1:n]

        tlist = collect(0.0:cfg.time.dt:cfg.time.t_end)

        # --- qubit frequency trajectories omega_i(t) for plotting (same closures) ---
        freq_labels = [String(cfg.qubits[k].name) for k in 1:nq]
        freq_traces = zeros(Float64, nq, length(tlist))
        for k in 1:nq
            p   = idx[cfg.qubits[k].name]
            w0  = elems[p].omega
            dev = devs[k]
            for (ti, t) in enumerate(tlist)
                freq_traces[k, ti] = dev === nothing ? w0 : w0 + dev(nothing, t)
            end
        end

        return (; H, psi0, c_ops, e_ops, labels, kinds, tlist,
                  freq_labels, freq_traces, mode = cfg.frequency.mode, dims)
    end

    """
        run_tuned_transfer(cfg) -> NamedTuple

    Build the system and run `mesolve` for a SINGLE `omega`. Returns the base
    trajectory tuple `(; tlist, expect, labels, kinds, freq_labels, freq_traces,
    mode)` plus a `snap` field:

    - `expect` is `(n_elements, n_times)` real expectation values aligned with
      `labels` (P_e of each qubit, photon number of the resonator); this is on the
      FULL `tlist` grid regardless of any `saveat` (QuantumToolbox records e_ops via
      a callback with `funcat = tlist`).
    - `snap` is `nothing` when there are no operations (no `[frequency.repeat]`), else
      the per-operation "state after each operation":
      `(; op, t, qubit, omega, expect (n_elements x N), states, dims)`. `expect`
      columns are the element populations after each operation; `states` is a `Vector`
      of N density matrices (`Qobj`) when `[collect].states = true`, else `nothing`.

    Snapshot times come from `cfg.frequency.snapshots` (`t_off` or `period_end` per
    `[collect].at`). When states are collected, populations are computed exactly from
    the saved density matrices; otherwise they are read off the full-grid `expect`.
    """
    function run_tuned_transfer(cfg)
        sys   = build_tuned_system(cfg)
        snaps = cfg.frequency.snapshots
        coll  = cfg.collect
        want_states = coll !== nothing && coll.states && !isempty(snaps)

        snap_t = Float64[s.snapshot_t for s in snaps]
        # Only pass `saveat` when full states are wanted; `expect` stays full-grid either way.
        kw  = want_states ? (; saveat = snap_t) : (;)
        sol = mesolve(sys.H, sys.psi0, sys.tlist, sys.c_ops;
                      e_ops = sys.e_ops, progress_bar = Val(false), kw...)

        tl     = collect(sol.times)
        expmat = Array(real.(sol.expect))       # (n_elements, n_times)

        base = (; tlist = tl, expect = expmat,
                  labels = sys.labels, kinds = sys.kinds,
                  freq_labels = sys.freq_labels, freq_traces = sys.freq_traces,
                  mode = sys.mode)
        isempty(snaps) && return (; base..., snap = nothing)

        snap = _collect_snapshots(sol, sys, snaps, snap_t, want_states, expmat)
        return (; base..., snap)
    end

    # Extract the state after each operation. With saved states, populations are the
    # exact `expect(num, rho)`; otherwise index the full-grid expect at the snapshot
    # time. Full states (when requested) are aligned by `sol.times_states` -- NEVER
    # positionally, because DiffEq's `save_start` may prepend the t0 state.
    function _collect_snapshots(sol, sys, snaps, snap_t, want_states, expmat)
        n_elem = length(sys.e_ops)
        n_snap = length(snaps)
        snap_expect = zeros(Float64, n_elem, n_snap)
        snap_states = want_states ? Vector{Any}(undef, n_snap) : nothing
        if want_states
            ts = collect(sol.times_states)
            for (k, t) in enumerate(snap_t)
                j   = argmin(abs.(ts .- t))
                rho = sol.states[j]
                snap_states[k] = rho
                for e in 1:n_elem
                    snap_expect[e, k] = real(expect(sys.e_ops[e], rho))
                end
            end
        else
            for (k, t) in enumerate(snap_t)
                j = argmin(abs.(sol.times .- t))
                snap_expect[:, k] = expmat[:, j]
            end
        end
        return (; op    = Int[s.op for s in snaps],
                  t     = snap_t,
                  qubit = String[String(s.qubit) for s in snaps],
                  omega = Float64[s.omega for s in snaps],
                  expect = snap_expect,
                  states = snap_states,
                  dims   = collect(Int, sys.dims))
    end

    # Rebuild a cfg whose repeat-generated windows are re-tuned to `om` (timings are
    # omega-independent). Explicit spectator `[[frequency.step]]` windows are preserved.
    function _cfg_at_omega(cfg, om)
        rep = cfg.frequency.repeat
        at  = cfg.collect === nothing ? "t_off" : cfg.collect.at
        expd = expand_repeat_windows(rep, om; at = at)
        rep_keys = Set((w.qubit, w.t_on, w.t_off) for w in expd.windows)
        explicit = [w for w in cfg.frequency.step if (w.qubit, w.t_on, w.t_off) ∉ rep_keys]
        step = vcat(explicit, expd.windows)
        freq = (; mode = cfg.frequency.mode, step = step, sine = cfg.frequency.sine,
                  snapshots = expd.snapshots, repeat = cfg.frequency.repeat)
        return merge(cfg, (; frequency = freq))
    end

    """
        run_tuned_transfer_sweep(cfg) -> NamedTuple

    Sweep the operation `omega` over `cfg.frequency.repeat.omega_grid`, collecting the
    state after every operation `k = 1..N` at each `omega`. Requires a
    `[frequency.repeat]` block (the operation-number axis `k` is realised within one
    run; only `omega` is looped). Returns:

    - `omega_vals`      : `Vector` of swept `omega` (angular rad/ns), length `n_omega`
    - `op`, `snap_t`    : operation index `1..N` and snapshot times (omega-independent)
    - `all_snap_expect` : `(n_elements, N, n_omega)` populations after each operation
    - `all_snap_states` : `(D, D, N, n_omega)` complex density matrices when
                          `[collect].states = true`, else `nothing`
    - `labels`, `kinds`, `dims`, `freq_labels` : element metadata (from the first omega)
    """
    function run_tuned_transfer_sweep(cfg)
        rep = cfg.frequency.repeat
        rep === nothing &&
            error("run_tuned_transfer_sweep: requires a [frequency.repeat] block")
        coll = cfg.collect
        want_states = coll !== nothing && coll.states
        omega_vals  = rep.omega_grid
        n_om = length(omega_vals)

        ref    = _cfg_at_omega(cfg, omega_vals[1])
        sysref = build_tuned_system(ref)
        n_elem = length(sysref.labels)
        N      = rep.count
        D      = prod(sysref.dims)

        op     = Int[s.op for s in ref.frequency.snapshots]
        snap_t = Float64[s.snapshot_t for s in ref.frequency.snapshots]

        all_snap_expect = zeros(Float64, n_elem, N, n_om)
        all_snap_states = want_states ? Array{ComplexF64}(undef, D, D, N, n_om) : nothing

        for (io, om) in enumerate(omega_vals)
            res = run_tuned_transfer(_cfg_at_omega(cfg, om))
            all_snap_expect[:, :, io] = res.snap.expect
            if want_states
                for k in 1:N
                    all_snap_states[:, :, k, io] = Array(res.snap.states[k].data)
                end
            end
        end

        return (; omega_vals = collect(Float64, omega_vals),
                  op, snap_t,
                  all_snap_expect, all_snap_states,
                  labels = sysref.labels, kinds = sysref.kinds,
                  dims   = collect(Int, sysref.dims),
                  freq_labels = sysref.freq_labels)
    end

end # module TunedTransferStudy
