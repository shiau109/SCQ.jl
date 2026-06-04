# coupled_qr / qr_coupling -- study workflow (compute). See ../../../CONVENTIONS.md.
#
# Category coupled_qr: studies needing qubit + resonator + coupling params
# (undriven). Static dispersive Hamiltonian:
#   H_tr = omega_r a'a + H_t - i g (n_t - n_g)(a - a')
# Diagonalize and label dressed eigenstates by their dominant bare |q,n>.

module QRCouplingStudy

    using SCQ, QuantumToolbox, LinearAlgebra
    export run_qr_coupling, dominant_bare_state

    "Dominant bare |q,n> label of a composite eigenvector (tensor(transmon,res))."
    function dominant_bare_state(v::AbstractVector, n_t::Int, n_res::Int)
        P   = abs2.(reshape(v, n_res, n_t))   # [n+1, q+1]
        idx = argmax(P)
        return idx[2] - 1, idx[1] - 1, P[idx]
    end

    """
        run_qr_coupling(cfg) -> NamedTuple

    `cfg` from `load_qr_coupling_config`. Returns bare transmon energies and the
    dressed |q,0> energies (GHz, relative to ground) vs transmon level q.
    """
    function run_qr_coupling(cfg)
        t_phys   = TransmonPhyParams(; cfg.qubit.physicsParams...)
        t_sim    = TransmonSimParams(; cfg.qubit.simParams...)
        res      = ResonatorPhyParams(; cfg.resonator.physicsParams...)
        n_res    = cfg.resonator.simParams.dim
        coupling = TransmonResonatorPhyParams(; cfg.coupling.physicsParams...)

        H_t, n_charge, _ = build_transmon_hamiltonian(t_phys, t_sim)
        n_t = t_sim.n_energy_cut === nothing ? size(H_t, 1) : t_sim.n_energy_cut
        a, I_t, I_r = destroy(n_res), qeye(n_t), qeye(n_res)
        ω_r, g, ng = res.omega, coupling.g, t_phys.ng

        H_tr = ω_r * tensor(I_t, a' * a) + tensor(H_t, I_r) -
               1im * g * tensor(n_charge - ng * I_t, a - a')
        λ, ψ, _ = eigenstates(H_tr)

        dressed_q0 = Dict{Int,Float64}()
        for k in eachindex(λ)
            q, n, _ = dominant_bare_state(vec(Array(ψ[k].data)), n_t, n_res)
            if n == 0 && !haskey(dressed_q0, q)
                dressed_q0[q] = real(λ[k] - λ[1]) / (2π)
            end
        end
        q_inds = sort(collect(keys(dressed_q0)))

        λ_t, _, _ = eigenstates(H_t)
        E_bare = real.(λ_t .- λ_t[1]) ./ (2π)

        return (; q_inds = q_inds,
                  E_dressed_q0 = [dressed_q0[q] for q in q_inds],
                  E_bare = E_bare)
    end

end # module QRCouplingStudy
