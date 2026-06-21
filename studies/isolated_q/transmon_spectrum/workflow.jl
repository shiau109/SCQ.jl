# isolated_q / transmon_spectrum -- study workflow (compute). See ../../../CONVENTIONS.md.
#
# Category isolated_q: studies needing only transmon (qubit) parameters. Sweeps a
# user-chosen variable -- the gate charge `ng` or the `Ej/Ec` ratio -- and returns
# the exact transmon eigen-spectrum (one value per level) at each point, plus the
# Duffing-approximation spectrum as an overlay reference. Absorbs the old
# `ng_sweep` and `jc_ratio` studies into one code path: only the axis moves, the
# observable (the spectrum) and the figure stay the same. Built on SCQ primitives;
# promote into src/ only once mature and reused by a second study.

module TransmonSpectrumStudy

    using SCQ, QuantumToolbox, LinearAlgebra
    export run_transmon_spectrum

    # Eigenvalues of a (possibly truncated) Hamiltonian, real, relative to ground.
    function _levels(H)
        λ, = eigenstates(H)
        e = real.(λ)
        return e .- e[1]
    end

    """
        run_transmon_spectrum(cfg) -> NamedTuple

    `cfg` from `load_transmon_spectrum_config`. Sweeps `cfg.sweep.variable`
    (`"ng"` or `"ej_ec_ratio"`) over `range(min, max; length)`; a single nominal
    point when `cfg.sweep === nothing`. At each value it builds the exact transmon
    Hamiltonian and the Duffing approximation, returning their spectra (relative
    to the ground state). Returns:

    - `variable`            : the swept axis name
    - `sweep_vals`          : the axis (length n)
    - `eigenvalues`         : (n, n_levels) exact transmon spectrum
    - `eigenvalues_duffing` : (n, n_levels) Duffing-approximation spectrum
    """
    function run_transmon_spectrum(cfg)
        phys = TransmonPhyParams(; cfg.component.physicsParams...)
        sim  = cfg.component.simParams === nothing ? TransmonSimParams() :
               TransmonSimParams(; cfg.component.simParams...)

        variable, vals = cfg.sweep === nothing ?
            ("ng", [phys.ng]) :
            (cfg.sweep.variable,
             collect(range(cfg.sweep.min, cfg.sweep.max; length = cfg.sweep.length)))

        rows    = Vector{Vector{Float64}}()
        rows_DO = Vector{Vector{Float64}}()
        for v in vals
            Ec, Ej, ng = if variable == "ng"
                (phys.Ec, phys.Ej, v)
            elseif variable == "ej_ec_ratio"
                (phys.Ec, v * phys.Ec, phys.ng)
            else
                error("run_transmon_spectrum: unsupported sweep variable \"$variable\"")
            end
            H, _, _ = build_transmon_hamiltonian(Ec, Ej, ng, sim.n_charge_cut, sim.n_energy_cut)
            push!(rows, _levels(H))
            ω, α = transmon_approx(Ej, Ec)
            H_DO, _ = build_duffing_hamiltonian(ω, α, sim.n_energy_cut)
            push!(rows_DO, _levels(H_DO))
        end

        return (; variable, sweep_vals = collect(Float64, vals),
                  eigenvalues         = Matrix(reduce(hcat, rows)'),
                  eigenvalues_duffing = Matrix(reduce(hcat, rows_DO)'))
    end

end # module TransmonSpectrumStudy
