# isolated_q / duffing_to_transmon -- study workflow (compute). See ../../../CONVENTIONS.md.
#
# Category isolated_q: studies needing only transmon (qubit) parameters. Given a
# Duffing oscillator target (omega, alpha), this study finds the exact transmon
# (Ej, Ec) reproducing it across the gate charge ng in [0, 0.5] (the charge-
# dispersion extremes), and compares the Duffing-model spectrum to the exact
# transmon spectrum at ng = 0 and ng = 0.5. It absorbs the old `transmon` (Duffing
# vs exact spectrum) and `get_ej_ec` (Ej/Ec vs ng) studies. Built on SCQ
# primitives; promote into src/ only once mature and reused by a second study.

module DuffingToTransmonStudy

    using SCQ, QuantumToolbox, LinearAlgebra, Optim
    export run_duffing_to_transmon, fit_transmon_params

    """
        fit_transmon_params(f01, alpha, ng; n_charge_cut=20, ...) -> (Ej, Ec)

    Find Ej, Ec reproducing target f01 (= omega_01) and anharmonicity `alpha` at
    gate charge `ng`, using the exact charge-basis spectrum. (Moved here from the
    retired isolated_q/get_ej_ec study -- the only piece still reused.)
    """
    function fit_transmon_params(f01_target, alpha_target, ng_target;
                                 n_charge_cut = 20, f_abstol = 1e-15,
                                 x_abstol = 1e-15, iterations = 10000)
        Ec_guess = -alpha_target
        Ej_guess = (f01_target - alpha_target)^2 / (8 * Ec_guess)
        function loss(p)
            Ej_try, Ec_try = p[1], p[2]
            (Ej_try <= 0 || Ec_try <= 0) && return Inf
            H, _, _ = build_transmon_hamiltonian(Ec_try, Ej_try, ng_target, n_charge_cut, nothing)
            ev   = eigvals(Symmetric(Matrix(H.data)))
            f01  = ev[2] - ev[1]
            alph = (ev[3] - ev[2]) - f01
            (f01 - f01_target)^2 + (alph - alpha_target)^2
        end
        opts = Optim.Options(f_abstol = f_abstol, x_abstol = x_abstol, iterations = iterations)
        r = optimize(loss, [Ej_guess, Ec_guess], NelderMead(), opts)
        Ej, Ec = Optim.minimizer(r)
        return Ej, Ec
    end

    # Eigenvalues of a (possibly truncated) Hamiltonian, real, relative to ground.
    function _levels(H)
        λ, = eigenstates(H)
        e = real.(λ)
        return e .- e[1]
    end

    """
        run_duffing_to_transmon(cfg) -> NamedTuple

    `cfg` from `load_duffing_to_transmon_config`. Returns arrays for the three
    figures (all energies in GHz):

    - `ng`, `Ej`, `Ec`           : fitted Ej(ng), Ec(ng) over range(0, 0.5; ng_length)
    - `index`                    : level index 0 .. n_energy_cut-1
    - `lambda_duffing`           : Duffing-model spectrum (relative to ground)
    - `lambda_ng0`, `lambda_ng5` : exact transmon spectrum at ng = 0 and ng = 0.5
                                   (with their fitted Ej, Ec), relative to ground
    - `omega`, `alpha`           : the Duffing target
    - `EjEc_ng0`, `EjEc_ng5`     : (Ej, Ec) at the two charge extremes
    """
    function run_duffing_to_transmon(cfg)
        omega = cfg.component.physicsParams.omega
        alpha = cfg.component.physicsParams.alpha
        sim   = cfg.component.simParams === nothing ? TransmonSimParams() :
                TransmonSimParams(; cfg.component.simParams...)
        ncc   = sim.n_charge_cut
        nlev  = sim.n_energy_cut === nothing ? 10 : sim.n_energy_cut

        # Fig 1: fitted Ej, Ec across the charge-dispersion range.
        ng = collect(range(0.0, 0.5, length = cfg.ng_length))
        Ej = similar(ng); Ec = similar(ng)
        for (i, g) in enumerate(ng)
            Ej[i], Ec[i] = fit_transmon_params(omega, alpha, g; n_charge_cut = ncc)
        end

        # Fig 2/3: spectra. Duffing reference + exact transmon at ng = 0 and 0.5.
        Ej0, Ec0 = fit_transmon_params(omega, alpha, 0.0; n_charge_cut = ncc)
        Ej5, Ec5 = fit_transmon_params(omega, alpha, 0.5; n_charge_cut = ncc)
        H_DO, _  = build_duffing_hamiltonian(omega, alpha, nlev)
        lambda_duffing = _levels(H_DO)
        lambda_ng0 = _levels(build_transmon_hamiltonian(Ec0, Ej0, 0.0, ncc, nlev)[1])
        lambda_ng5 = _levels(build_transmon_hamiltonian(Ec5, Ej5, 0.5, ncc, nlev)[1])

        return (; ng, Ej, Ec,
                  index = collect(0:(nlev - 1)),
                  lambda_duffing, lambda_ng0, lambda_ng5,
                  omega, alpha, EjEc_ng0 = (Ej0, Ec0), EjEc_ng5 = (Ej5, Ec5))
    end

end # module DuffingToTransmonStudy
