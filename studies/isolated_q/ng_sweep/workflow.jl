# isolated_q / ng_sweep -- study workflow (compute). See ../../../CONVENTIONS.md.
# Charge-dispersion: transmon eigenvalues vs gate charge n_g.

module NgSweepStudy

    using SCQ, QuantumToolbox, LinearAlgebra
    export run_ng_sweep

    """
        run_ng_sweep(cfg; ng_values=range(0,0.5,length=51)) -> NamedTuple

    `cfg` from `load_eigenstate_config`. Sweeps n_g and returns the eigenvalue
    matrix `(n_ng, n_levels)` (absolute, rad/ns).
    """
    function run_ng_sweep(cfg; ng_values = range(0.0, 0.5, length = 51))
        phys = TransmonPhyParams(; cfg.component.physicsParams...)
        sim  = TransmonSimParams(; cfg.component.simParams...)
        rows = Vector{Vector{Float64}}()
        for ng in ng_values
            H, _, _ = build_transmon_hamiltonian(phys.Ec, phys.Ej, ng,
                                                 sim.n_charge_cut, sim.n_energy_cut)
            λ, _, _ = eigenstates(H)
            push!(rows, real.(λ))
        end
        return (; ng = collect(Float64, ng_values),
                  eigenvalues = Matrix(reduce(hcat, rows)'))   # (n_ng, n_levels)
    end

end # module NgSweepStudy
