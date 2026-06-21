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
#
# The computation is parameterized by the qubit-qubit detuning Delta = w1 - w2.
# `run_qq_coupling(cfg)` evaluates it over a Delta axis: a single nominal point
# when `cfg.sweep === nothing`, or the materialized `[sweep]` range otherwise.
# A single operating point is therefore the degenerate length-1 sweep, so the
# output schema (arrays over Delta) is the same in both cases.

module QQCouplingStudy

    using SCQ, QuantumToolbox, LinearAlgebra
    export run_qq_coupling, qq_chi_zz, find_dressed_index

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
        qq_chi_zz(omega1, alpha1, omega2, alpha2, g, n1, n2) -> NamedTuple

    Per-point kernel: build two coupled Duffing oscillators at the given
    frequencies / anharmonicities and exchange coupling `g`, diagonalize, and
    extract the cross-Kerr / ZZ shifts. `n1`, `n2` are the Fock truncations.
    All energies in the same units as the inputs (GHz). Returns:

    - `chi_perturb`, `zz_perturb`  : second-order perturbative shifts
                                     (`Delta = omega1 - omega2`)
    - `chi_numerical`              : numerical single-excitation shifts [chi_q1, chi_q2]
    - `zz_numerical`               : ZZ = E11 - E10 - E01 + E00 (dressed-state labeled)
    - `lambda`                     : full dressed spectrum (relative to the ground state)
    - `idx`, `overlap`             : dressed indices / overlaps of bare |00>,|01>,|10>,|11>

    NOTE: `chi_perturb` diverges at `Delta -> 0`, and `zz_perturb` at
    `Delta = alpha2` or `Delta = -alpha1`. Near `Delta ~ 0` the bare |10>/|01>
    states hybridize (avoided crossing), so the max-overlap labeling can collide
    and the numerical shifts become ill-defined exactly on resonance.
    """
    function qq_chi_zz(omega1, alpha1, omega2, alpha2, g, n1, n2)
        H1, a1 = build_duffing_hamiltonian(omega1, alpha1, n1)
        H2, a2 = build_duffing_hamiltonian(omega2, alpha2, n2)
        I1, I2 = qeye(n1), qeye(n2)

        H_bare = tensor(H1, I2) + tensor(I1, H2)
        H_int  = g * exchange_coupling_op(tensor(a1, I2), tensor(I1, a2))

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

        return (; chi_perturb, zz_perturb, chi_numerical, zz_numerical,
                  lambda = real.(lambda_s .- lambda_s[1]),
                  idx = [idx00, idx01, idx10, idx11],
                  overlap = [ov00, ov01, ov10, ov11])
    end

    """
        run_qq_coupling(cfg) -> NamedTuple

    `cfg` from `load_qq_coupling_config`. Sweeps the qubit-qubit detuning
    `Delta = omega1 - omega2` by holding qubit 2 fixed and setting
    `omega1 = omega2 + Delta` (qubit 1's anharmonicity is held at its nominal
    value -- a pure detuning sweep). The Delta axis is a single nominal point
    when `cfg.sweep === nothing`, else `range(min, max; length)` from the
    `[sweep]` block. Returns arrays over Delta (all energies in GHz):

    - `delta`                          : detuning axis (length n)
    - `omega1`                         : per-point omega1 = omega2 + delta (length n)
    - `omega2`, `alpha1`, `alpha2`, `g`: fixed scalars
    - `chi_perturb`, `zz_perturb`      : perturbative shifts vs delta (length n)
    - `chi1_numerical`, `chi2_numerical`: numerical single-excitation shifts vs delta
    - `zz_numerical`                   : numerical ZZ vs delta (length n)
    - `overlap`                        : (n, 4) dressed-state labeling overlaps
                                         (diagnostics; columns |00>,|01>,|10>,|11>)
    """
    function run_qq_coupling(cfg)
        omega1_nom, alpha1 = transmon_approx(cfg.qubit1.physicsParams.Ej, cfg.qubit1.physicsParams.Ec)
        omega2,     alpha2 = transmon_approx(cfg.qubit2.physicsParams.Ej, cfg.qubit2.physicsParams.Ec)
        n1 = cfg.qubit1.simParams.n_energy_cut
        n2 = cfg.qubit2.simParams.n_energy_cut
        g  = ExchangeCouplingPhyParams(; cfg.coupling.physicsParams...).g

        # Detuning axis: nominal single point, or the [sweep] range.
        delta = cfg.sweep === nothing ?
            [omega1_nom - omega2] :
            collect(range(cfg.sweep.min, cfg.sweep.max; length = cfg.sweep.length))

        n = length(delta)
        omega1         = Vector{Float64}(undef, n)
        chi_perturb    = Vector{Float64}(undef, n)
        zz_perturb     = Vector{Float64}(undef, n)
        chi1_numerical = Vector{Float64}(undef, n)
        chi2_numerical = Vector{Float64}(undef, n)
        zz_numerical   = Vector{Float64}(undef, n)
        overlap        = Matrix{Float64}(undef, n, 4)
        for (i, d) in enumerate(delta)
            w1 = omega2 + d
            r  = qq_chi_zz(w1, alpha1, omega2, alpha2, g, n1, n2)
            omega1[i]         = w1
            chi_perturb[i]    = r.chi_perturb
            zz_perturb[i]     = r.zz_perturb
            chi1_numerical[i] = r.chi_numerical[1]
            chi2_numerical[i] = r.chi_numerical[2]
            zz_numerical[i]   = r.zz_numerical
            overlap[i, :]    .= r.overlap
        end

        return (; delta = collect(Float64, delta), omega1, omega2, alpha1, alpha2, g,
                  chi_perturb, zz_perturb, chi1_numerical, chi2_numerical,
                  zz_numerical, overlap)
    end

end # module QQCouplingStudy
