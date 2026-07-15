# studies/switched_transfer -- study workflow (compute). See ../../CONVENTIONS.md.
#
# Open-system dynamics of an arbitrary qubit+resonator network (former category
# coupled_network: network + couplings + decay). This study switches the
# (exchange) couplings on/off as box pulses to move an excitation through the
# graph, and tracks where it goes.
#
# Generic graph builder: walk the device's elements + scheduled couplings and
# assemble H(t), psi0, c_ops, e_ops -- so the same code handles this 3Q+1R star
# and any other topology. Promotion candidate for src/ once a 2nd study needs it
# (CONVENTIONS sec. 1). All couplings are exchange: g (b_i' b_j + b_i b_j').

module SwitchedTransferStudy

    using SCQ, QuantumToolbox
    export build_coupled_system, run_switched_transfer

    """
        build_coupled_system(cfg) -> NamedTuple

    `cfg` from `load_coupled_dynamics_config`. Returns
    `(; H, psi0, c_ops, e_ops, labels, kinds, tlist, windows)`:

    - `H`       : `QobjEvo` -- static Sum_i omega_i n_i plus, per scheduled coupling,
                  a box-gated exchange term `box(t_on,t_off)*g*(b_i' b_j + b_i b_j')`
    - `psi0`    : product state, qubits named in `cfg.initial.excited` set to |e>
    - `c_ops`   : `sqrt(rate)*b` for every element with a positive loss
                  (qubit `gamma`, resonator `kappa_i`)
    - `e_ops`   : number operator of every element (qubit |e> population / photon n)
    - `labels`  : element names, aligned with `e_ops`
    - `kinds`   : element kind ("qubit"/"resonator"), aligned with `labels`; lets a
                  plotter distinguish qubit P_e from resonator photon number
    - `windows` : `Vector` of `(coupling, t_on, t_off)` for plotting/provenance

    Element order is qubits (in `cfg` order) then the resonator. Frequencies/rates
    are used as given (angular, rad/ns); no 2pi conversion.
    """
    function build_coupled_system(cfg)
        # --- ordered elements: qubits then resonator ---
        # Build each element's physics struct, then reduce to the generic
        # (omega, loss, dim) tuple the graph assembler below works with. A qubit
        # is definitionally 2-level, so its dim is forced to 2 (QubitPhyParams
        # carries no dim); the resonator keeps a task-tunable Fock truncation.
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

        # --- static part: bare element energies ---
        H0 = sum(elems[p].omega * num[p] for p in 1:n)

        # --- scheduled exchange couplings as box-gated QobjEvo terms ---
        coup = Dict{Symbol,Tuple{Int,Int,Float64}}()
        for c in cfg.couplings
            i = idx[Symbol(c.entry.target_1)]
            j = idx[Symbol(c.entry.target_2)]
            coup[c.name] = (i, j, Float64(c.entry.physicsParams.g))
        end

        pairs = Tuple[]
        windows = NamedTuple[]
        for s in cfg.schedule
            (i, j, g) = coup[Symbol(s.coupling)]
            C = exchange_coupling_op(b[i], b[j])
            coef = let g = g, ton = s.t_on, toff = s.t_off
                (p, t) -> (ton <= t < toff) ? g : 0.0
            end
            push!(pairs, (C, coef))
            push!(windows, (; coupling = s.coupling, t_on = s.t_on, t_off = s.t_off))
        end
        H = QobjEvo((H0, pairs...))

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
        return (; H, psi0, c_ops, e_ops, labels, kinds, tlist, windows)
    end

    """
        run_switched_transfer(cfg) -> NamedTuple

    Build the system and run `mesolve`. Returns `(; tlist, expect, labels, kinds, windows)`
    where `expect` is `(n_elements, n_times)` real expectation values aligned with
    `labels` (e.g. P_e of each qubit, photon number of the resonator). `kinds` gives
    each element's kind ("qubit"/"resonator"), aligned with `labels`.
    """
    function run_switched_transfer(cfg)
        sys = build_coupled_system(cfg)
        sol = mesolve(sys.H, sys.psi0, sys.tlist, sys.c_ops;
                      e_ops = sys.e_ops, progress_bar = Val(false))
        return (; tlist = collect(sol.times),
                  expect = Array(real.(sol.expect)),
                  labels = sys.labels,
                  kinds = sys.kinds,
                  windows = sys.windows)
    end

end # module SwitchedTransferStudy
