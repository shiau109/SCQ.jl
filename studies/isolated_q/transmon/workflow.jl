# isolated_q / transmon -- study workflow (compute). See ../../../CONVENTIONS.md.
#
# Category isolated_q: studies needing only transmon (qubit) parameters.
# This study compares the exact charge-basis transmon spectrum to the Duffing
# (Kerr oscillator) approximation. Built on SCQ primitives; promote into src/
# only once mature and reused by a second study.

module TransmonStudy

    using SCQ            # Transmon (build_transmon_hamiltonian, transmon_approx), DuffingOscillator
    using QuantumToolbox # eigenstates
    using LinearAlgebra

    export run_transmon

    """
        run_transmon(cfg) -> NamedTuple

    `cfg` is from `load_eigenstate_config`. Returns the charge-basis spectrum,
    the Duffing-approximation spectrum, and the Duffing parameters.
    """
    function run_transmon(cfg)
        phys = TransmonPhyParams(; cfg.component.physicsParams...)
        sim  = TransmonSimParams(; cfg.component.simParams...)

        H_cpb, n_charge, _cos_phi = build_transmon_hamiltonian(phys, sim)
        λ_cpb, _ψ, U_cpb = eigenstates(H_cpb)

        ω_q, α = transmon_approx(phys)
        H_DO, _a = build_duffing_hamiltonian(ω_q, α, sim.n_energy_cut)
        λ_DO, _, _ = eigenstates(H_DO)

        return (
            λ_cpb       = real.(λ_cpb),
            λ_DO        = real.(λ_DO),
            omega_q     = ω_q,
            alpha       = α,
            n_energy_cut = sim.n_energy_cut,
        )
    end

end # module TransmonStudy
