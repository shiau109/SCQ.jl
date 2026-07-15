# studies/parametric_2Q1C -- study workflow (compute). See ../../CONVENTIONS.md.
#
# Requires two Duffing data qubits + one Duffing tunable coupler with exchange
# couplings q1-c, q2-c, q1-q2 (device physicsParams.g_const). The coupler
# frequency is parametrically modulated (mode "ideal": ideal sinusoid; mode
# "flux": flux -> Ej_eff -> transmon_approx pipeline) to drive excitation
# transfer between the data qubits. Tracks ALL basis-state populations.
#
# UNITS: TOML stores plain GHz / ns; this workflow applies 2pi exactly once per
# quantity when assembling H(t) and c_ops (energy prefactors at the QobjEvo /
# drift level; modulation frequencies inside the cos phases). This deviates
# from switched_transfer / parametric_drive (whose TOMLs are pre-multiplied
# angular rad/ns) and follows CONVENTIONS.md rule 3.
#
# Couplings follow g(t) = g_const * sqrt(omega_a * omega_b(t)) (GHz): q1-c and
# q2-c breathe with the coupler modulation; the direct q1-q2 link is static.

module Parametric2Q1CStudy

    using SCQ, QuantumToolbox
    export build_2q1c_system, make_omega_c_of_t, run_parametric_2q1c

    """
        build_2q1c_system(cfg) -> NamedTuple

    `cfg` from `load_parametric_2q1c_config`. Builds every modulation-independent
    piece once (reused across sweep points). Tensor order (q1, q2, c). Returns
    `(; H0, num_c, X1c, X2c, c_ops, psi0, e_ops, labels, dims, tlist)`:

    - `H0`     : static drift -- Duffing energies (coupler parked at omega_c0)
                 + the static direct q1-q2 exchange. The single 2pi enters here.
    - `num_c`  : coupler number operator (joint space) for the modulation term
    - `X1c`, `X2c` : exchange operators a'b + ab' (joint space) for the q-c links
    - `c_ops`  : `sqrt(2pi*gamma)*a` per element with positive gamma
    - `e_ops`  : projectors onto ALL basis states |n_q1 n_q2 n_c>
    - `labels` : basis-state labels aligned with `e_ops`, e.g. "|100>"
    """
    function build_2q1c_system(cfg)
        dims = [cfg.dims.q1, cfg.dims.q2, cfg.dims.c]   # tensor order (q1, q2, c)
        embed(op, p) = tensor((i == p ? op : qeye(dims[i]) for i in 1:3)...)
        b    = [embed(destroy(dims[p]), p) for p in 1:3]
        num  = [b[p]' * b[p] for p in 1:3]
        kerr = [b[p]' * b[p]' * b[p] * b[p] for p in 1:3]
        elems = (cfg.q1, cfg.q2, cfg.c)

        X12 = exchange_coupling_op(b[1], b[2])
        X1c = exchange_coupling_op(b[1], b[3])
        X2c = exchange_coupling_op(b[2], b[3])

        # Drift: Duffing energies (coupler at its parking frequency omega_c0)
        # + static direct q1-q2 exchange. The single 2*pi enters HERE.
        H0 = sum(2pi * elems[p].omega * num[p] + 2pi * (elems[p].alpha / 2) * kerr[p]
                 for p in 1:3) +
             2pi * cfg.g_q1q2 * sqrt(cfg.q1.omega * cfg.q2.omega) * X12

        c_ops = [sqrt(2pi * elems[p].gamma) * b[p] for p in 1:3 if elems[p].gamma > 0]
        psi0  = tensor((fock(dims[p], cfg.initial.levels[p]) for p in 1:3)...)

        # All basis-state projectors + labels "|n1 n2 nc>" (q1, q2, coupler).
        states = [(n1, n2, nc) for n1 in 0:dims[1]-1
                               for n2 in 0:dims[2]-1
                               for nc in 0:dims[3]-1]
        labels = ["|$(n1)$(n2)$(nc)>" for (n1, n2, nc) in states]
        e_ops  = map(states) do (n1, n2, nc)
            ket = tensor(fock(dims[1], n1), fock(dims[2], n2), fock(dims[3], nc))
            ket * ket'
        end

        tlist = collect(0.0:cfg.time.dt:cfg.time.t_end)
        return (; H0, num_c = num[3], X1c, X2c, c_ops, psi0, e_ops, labels, dims, tlist)
    end

    """
        make_omega_c_of_t(cfg, tlist; A_m=nothing, omega_m=nothing, omega_flux=nothing)
            -> (t -> omega_c in GHz)

    Coupler-frequency closure shared by the modulation term and both q-c
    coupling coefficients. Keyword overrides serve the sweep loop. Returns a
    plain-GHz function of time (ns); its 2pi is applied by the H(t) coefficients.

    - mode "ideal": omega_c(t) = omega_c0 + A_m*cos(2pi*omega_m*t + phi).
    - mode "flux": flux_pulse -> Ej_eff -> transmon_approx per time sample
      (same pipeline as ParametricDrive.generate_wq_t, reimplemented here to
      thread the SQUID asymmetry `d` and the GHz->angular phase), precomputed
      over `tlist` and wrapped in a clamped linear-interpolation closure.
    """
    function make_omega_c_of_t(cfg, tlist; A_m = nothing, omega_m = nothing,
                               omega_flux = nothing)
        md, wc0 = cfg.modulation, cfg.c.omega
        if md.mode == "ideal"
            A   = something(A_m, md.A_m)
            wm  = something(omega_m, md.omega_m)
            phi = md.phi
            return t -> wc0 + A * cos(2pi * wm * t + phi)
        else
            wf   = something(omega_flux, md.omega_flux)
            data = [transmon_approx(
                        Ej_eff(md.Ej,
                               md.DC_flux + md.A_flux * cos(2pi * wf * t + md.phi_flux),
                               md.d),
                        md.Ec)[1]
                    for t in tlist]
            t0, dt, npts = tlist[1], tlist[2] - tlist[1], length(tlist)
            return t -> begin        # clamped linear interpolation over tlist
                x = (t - t0) / dt + 1
                i = floor(Int, x)
                i < 1     && return data[1]
                i >= npts && return data[end]
                data[i] + (data[i + 1] - data[i]) * (x - i)
            end
        end
    end

    # H(t) as QobjEvo: static drift + three (operator, coefficient) pairs. The
    # closures capture everything they need; no solver params are used.
    function _assemble_H(sys, cfg, omega_c_of_t)
        coef_c = let f = omega_c_of_t, wc0 = cfg.c.omega
            (p, t) -> 2pi * (f(t) - wc0)
        end
        coef_1c = let f = omega_c_of_t, g = cfg.g_q1c, w = cfg.q1.omega
            (p, t) -> 2pi * g * sqrt(w * f(t))
        end
        coef_2c = let f = omega_c_of_t, g = cfg.g_q2c, w = cfg.q2.omega
            (p, t) -> 2pi * g * sqrt(w * f(t))
        end
        return QobjEvo((sys.H0, (sys.num_c, coef_c), (sys.X1c, coef_1c),
                        (sys.X2c, coef_2c)))
    end

    # Closed system (no positive gamma) -> sesolve; otherwise mesolve.
    function _solve(H, sys)
        sol = isempty(sys.c_ops) ?
            sesolve(H, sys.psi0, sys.tlist; e_ops = sys.e_ops,
                    progress_bar = Val(false)) :
            mesolve(H, sys.psi0, sys.tlist, sys.c_ops; e_ops = sys.e_ops,
                    progress_bar = Val(false))
        return Array(real.(sol.expect))     # (n_states, n_times)
    end

    """
        run_parametric_2q1c(cfg) -> NamedTuple

    Single run (no `[sweep]`): `(; mode=:single, tlist, populations, labels)`
    with `populations` `(n_states, n_times)`.

    Sweep: `(; mode=:sweep, tlist, sweep_vals, sweep_param, all_populations,
    labels)` with `all_populations` `(n_states, n_times, n_sweep)`. Only the
    coupler-frequency closure is rebuilt per point; the system is built once.
    """
    function run_parametric_2q1c(cfg)
        sys = build_2q1c_system(cfg)
        if isnothing(cfg.sweep)
            pops = _solve(_assemble_H(sys, cfg, make_omega_c_of_t(cfg, sys.tlist)), sys)
            return (; mode = :single, tlist = sys.tlist, populations = pops,
                      labels = sys.labels)
        end
        sw = cfg.sweep
        sweep_vals = collect(LinRange(sw.start, sw.stop, sw.num_points))
        all_populations = zeros(Float64, length(sys.labels), length(sys.tlist),
                                length(sweep_vals))
        for (k, sv) in enumerate(sweep_vals)
            f_k = sw.param == "omega_m" ? make_omega_c_of_t(cfg, sys.tlist; omega_m = sv) :
                  sw.param == "A_m"     ? make_omega_c_of_t(cfg, sys.tlist; A_m = sv) :
                                          make_omega_c_of_t(cfg, sys.tlist; omega_flux = sv)
            all_populations[:, :, k] = _solve(_assemble_H(sys, cfg, f_k), sys)
        end
        return (; mode = :sweep, tlist = sys.tlist, sweep_vals,
                  sweep_param = sw.param, all_populations, labels = sys.labels)
    end

end # module Parametric2Q1CStudy
