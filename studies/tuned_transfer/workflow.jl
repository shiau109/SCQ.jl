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
    export build_tuned_system, run_tuned_transfer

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
                  freq_labels, freq_traces, mode = cfg.frequency.mode)
    end

    """
        run_tuned_transfer(cfg) -> NamedTuple

    Build the system and run `mesolve`. Returns
    `(; tlist, expect, labels, kinds, freq_labels, freq_traces, mode)` where
    `expect` is `(n_elements, n_times)` real expectation values aligned with
    `labels` (P_e of each qubit, photon number of the resonator), and
    `freq_traces` is `(n_qubits, n_times)` angular-rad/ns frequency trajectories
    aligned with `freq_labels`.
    """
    function run_tuned_transfer(cfg)
        sys = build_tuned_system(cfg)
        sol = mesolve(sys.H, sys.psi0, sys.tlist, sys.c_ops;
                      e_ops = sys.e_ops, progress_bar = Val(false))
        return (; tlist = collect(sol.times),
                  expect = Array(real.(sol.expect)),
                  labels = sys.labels,
                  kinds = sys.kinds,
                  freq_labels = sys.freq_labels,
                  freq_traces = sys.freq_traces,
                  mode = sys.mode)
    end

end # module TunedTransferStudy
