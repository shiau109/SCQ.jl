# isolated_q / jc_ratio -- study workflow (compute). See ../../../CONVENTIONS.md.
# Transmon frequency & anharmonicity vs Ej/Ec ratio: exact vs Duffing approx.

module JCRatioStudy

    using SCQ, QuantumToolbox, LinearAlgebra
    export run_jc_ratio

    """
        run_jc_ratio(cfg; ratios=20:2:120) -> NamedTuple

    `cfg` from `load_eigenstate_config`. Sweeps Ej = ratio * Ec at fixed Ec/ng
    and returns exact (charge-basis) and approximate (Duffing) omega_01 and
    anharmonicity (rad/ns).
    """
    function run_jc_ratio(cfg; ratios = 20:2:120)
        phys = TransmonPhyParams(; cfg.component.physicsParams...)
        sim  = TransmonSimParams(; cfg.component.simParams...)
        Ec = phys.Ec
        w01_exact = Float64[]; a_exact = Float64[]
        w01_approx = Float64[]; a_approx = Float64[]
        for r in ratios
            Ej = r * Ec
            H, _, _ = build_transmon_hamiltonian(Ec, Ej, phys.ng,
                                                 sim.n_charge_cut, sim.n_energy_cut)
            λ, _, _ = eigenstates(H)
            w01 = real(λ[2] - λ[1])
            push!(w01_exact, w01)
            push!(a_exact, real(λ[3] - λ[2]) - w01)
            wq, al = transmon_approx(Ej, Ec)
            push!(w01_approx, wq); push!(a_approx, al)
        end
        return (; ratio = collect(Float64, ratios),
                  w01_exact, alpha_exact = a_exact,
                  w01_approx, alpha_approx = a_approx)
    end

end # module JCRatioStudy
