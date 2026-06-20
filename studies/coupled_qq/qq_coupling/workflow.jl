# coupled_qq / qq_coupling -- study workflow (compute). See ../../../CONVENTIONS.md.
#
# Category coupled_qq: studies needing two qubits + a qubit-qubit exchange
# coupling (undriven). Each transmon is approximated as a Duffing oscillator; the
# static two-qubit Hamiltonian is
#   H = w1 a1'a1 + (a1/2) a1'a1'a1a1  (x) I2  +  I1 (x) (w2 ...)  +  g (a1 a2' + a1' a2)
# where the last term is the transverse / XY (exchange) coupling built by the
# ExchangeCoupling composite. Diagonalize H, label the lowest dressed states by
# their dominant bare |q1,q2>, and extract the cross-Kerr (chi) and ZZ shifts
# (perturbative vs numerical).

module QQCouplingStudy

    using SCQ, QuantumToolbox, LinearAlgebra
    export run_qq_coupling, find_dressed_index

    """
        find_dressed_index(psi_bare, psi_dressed) -> (idx, overlap)

    Index of the dressed eigenvector with the largest |<bare|dressed>|^2 overlap
    with `psi_bare`, and that overlap. Used to label dressed states by their
    dominant bare two-qubit product state.
    """
    function find_dressed_index(psi_bare, psi_dressed)
        overlaps = [abs2((psi_bare' * psi)[1]) for psi in psi_dressed]
        idx = argmax(overlaps)
        return idx, overlaps[idx]
    end

    """
        run_qq_coupling(cfg) -> NamedTuple

    `cfg` from `load_qq_coupling_config`. Builds two coupled Duffing oscillators
    and extracts the cross-Kerr / ZZ coupling. Returns (all energies in the same
    units as the device config, i.e. GHz):

    - `omega`, `alpha` : per-qubit Duffing frequency / anharmonicity (length 2)
    - `g`              : qubit-qubit coupling
    - `chi_perturb`, `zz_perturb`     : second-order perturbative shifts
    - `chi_numerical`  : numerical single-excitation shifts [chi_q1, chi_q2]
    - `zz_numerical`   : robust ZZ = E11 - E10 - E01 + E00 (dressed-state labeled)
    - `lambda`         : full dressed spectrum (relative to the ground state)
    - `idx`, `overlap` : dressed indices / overlaps of bare |00>,|01>,|10>,|11>
    """
    function run_qq_coupling(cfg)
        omega1, alpha1 = transmon_approx(cfg.qubit1.physicsParams.Ej, cfg.qubit1.physicsParams.Ec)
        omega2, alpha2 = transmon_approx(cfg.qubit2.physicsParams.Ej, cfg.qubit2.physicsParams.Ec)
        n1 = cfg.qubit1.simParams.n_energy_cut
        n2 = cfg.qubit2.simParams.n_energy_cut
        coupling = ExchangeCouplingPhyParams(; cfg.coupling.physicsParams...)
        g = coupling.g

        H1, a1 = build_duffing_hamiltonian(omega1, alpha1, n1)
        H2, a2 = build_duffing_hamiltonian(omega2, alpha2, n2)
        I1, I2 = qeye(n1), qeye(n2)

        H_bare      = tensor(H1, I2) + tensor(I1, H2)
        H_int       = g * exchange_coupling_op(tensor(a1, I2), tensor(I1, a2))

        lambda_s, psi_s, _ = eigenstates(H_bare + H_int)

        # --- perturbative (second order) ---
        Delta       = omega1 - omega2
        chi_perturb = g^2 / Delta
        zz_perturb  = 2 * g^2 * (1 / (Delta - alpha2) - 1 / (Delta + alpha1))

        # --- numerical, via dominant-bare-state labeling ---
        bare(q1, q2) = tensor(fock(n1, q1), fock(n2, q2))
        idx00, ov00 = find_dressed_index(bare(0, 0), psi_s)
        idx01, ov01 = find_dressed_index(bare(0, 1), psi_s)
        idx10, ov10 = find_dressed_index(bare(1, 0), psi_s)
        idx11, ov11 = find_dressed_index(bare(1, 1), psi_s)

        E00 = real(lambda_s[idx00])
        E01 = real(lambda_s[idx01])
        E10 = real(lambda_s[idx10])
        E11 = real(lambda_s[idx11])
        # Single-excitation shifts relative to the bare transition frequencies.
        chi_numerical = [E10 - E00 - omega1, E01 - E00 - omega2]
        zz_numerical  = E11 - E10 - E01 + E00

        return (; omega = [omega1, omega2], alpha = [alpha1, alpha2], g,
                  chi_perturb, zz_perturb, chi_numerical, zz_numerical,
                  lambda = real.(lambda_s .- lambda_s[1]),
                  idx = [idx00, idx01, idx10, idx11],
                  overlap = [ov00, ov01, ov10, ov11])
    end

end # module QQCouplingStudy
