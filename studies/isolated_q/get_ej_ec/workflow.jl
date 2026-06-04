# isolated_q / get_ej_ec -- study workflow (compute). See ../../../CONVENTIONS.md.
#
# Device-DESIGN study: given target f01 and anharmonicity, fit the transmon
# Ej, Ec (exact charge-basis Hamiltonian). This is the one study with no input
# device config -- it PRODUCES device parameters. Its task config holds targets.

module GetEjEcStudy

    using SCQ, QuantumToolbox, LinearAlgebra, Optim
    export fit_transmon_params, get_ej_ec_band

    """
        fit_transmon_params(f01, alpha, ng; n_charge_cut=20, ...) -> (Ej, Ec)

    Find Ej, Ec reproducing target f01 and anharmonicity at offset charge `ng`,
    using the exact charge-basis spectrum (rad/ns convention matching f01/alpha).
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

    "Band of (Ej, Ec) across the charge-dispersion extremes ng=0 and ng=0.5."
    function get_ej_ec_band(f01_target, alpha_target; n_charge_cut = 20, kwargs...)
        Ej0, Ec0 = fit_transmon_params(f01_target, alpha_target, 0.0; n_charge_cut = n_charge_cut, kwargs...)
        Ej5, Ec5 = fit_transmon_params(f01_target, alpha_target, 0.5; n_charge_cut = n_charge_cut, kwargs...)
        return (Ej_lower = min(Ej0, Ej5), Ej_upper = max(Ej0, Ej5)),
               (Ec_lower = min(Ec0, Ec5), Ec_upper = max(Ec0, Ec5))
    end

end # module GetEjEcStudy
