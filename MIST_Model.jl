# module MIST_Model
using QuantumToolbox, SparseArrays, LinearAlgebra
    # export SimParams, simulate_mist, transmon_eigenproperties, get_alpha_func,update_params


@kwdef struct ParamsTransmonChargeBasis
    E_C::Float64
    E_J::Float64
    n_g::Float64
    
    # Simulation Dimensions
    N_charge::Int 
end

@kwdef struct ParamsTransmonEnergyBasis
    energy::Vector{Float64}
    anharmonicity::Float64
end



function transmon_eigenproperties(p::ParamsTransmonChargeBasis; truncation::Int=15)
    
    if p.N_charge < truncation
        error("Truncation level $truncation exceeds available charge basis size $(p.N_charge)")
    end

    dim = 2 * p.N_charge + 1
    charge_range = -p.N_charge:p.N_charge
    
    # Diagonal: 4*Ec*(n - ng)^2 + Ej
    diag_vals = [4 * p.E_C * (n - p.n_g)^2 + p.E_J for n in charge_range]
    H_diag = spdiagm(0 => diag_vals)
    
    # Off-diagonal: -Ej/2
    H_off = spdiagm(1 => fill(-p.E_J/2.0, dim-1), -1 => fill(-p.E_J/2.0, dim-1))
    
    H_cpb = H_diag + H_off
    
    # Solve Eigenproblem (using dense Matrix since dimension is usually small)
    evals, evecs = eigen(Matrix(H_cpb))
    
    # Extract energies
    energies = evals[1:truncation]
    # energies .-= energies[1] 

    if length(energies) > 2
        # ω_01 = E1 - E0
        w_01 = energies[2] - energies[1]
        # ω_12 = E2 - E1
        w_12 = energies[3] - energies[2]
        
        # Anharmonicity alpha = ω_12 - ω_01
        anharmonicity = w_12 - w_01
    else
        anharmonicity = 0.0
        @warn "Truncation too low to calculate anharmonicity (need at least 3 levels)."
    end

    # Charge operator in eigenbasis
    n_op = spdiagm(0 => charge_range)
    U = evecs[:, 1:truncation]
    
    n_eigenbasis = U' * n_op * U
    
    # Enforce Hermiticity to clean up numerical noise
    n_eigenbasis = Hermitian(n_eigenbasis)
    
    params_out = ParamsTransmonEnergyBasis(
        energy = energies,
        anharmonicity = anharmonicity
    )
    
    return params_out, n_eigenbasis, H_cpb
end

@kwdef struct ParamsResonator
    # System Frequencies
    omega_r::Float64   # Resonator frequency (ω_r_tilde)
    omega_d::Float64   # Drive frequency (ω_d)
    
    # System Rates
    kappa::Float64     # Decay rate (κ)
    epsilon::Float64   # Drive amplitude (ε)
    
    # Initial Condition (default to vacuum)
    alpha_0::ComplexF64 = 0.0 + 0.0im 
end



function get_alpha_analytical(t::Float64, p::ParamsResonator)
    Delta = p.omega_r - p.omega_d
    Gamma = (p.kappa / 2.0) + (im * Delta)
    alpha_ss = (-im * p.epsilon) / Gamma
    return alpha_ss + (p.alpha_0 - alpha_ss) * exp(-Gamma * t)
end

function get_n01(n_eigenbasis::AbstractMatrix)
    # <0| corresponds to row index 1 (Julia is 1-based)
    # |1> corresponds to col index 2
    return n_eigenbasis[1, 2]
end

function calculate_coupling_array(n_eigenbasis::AbstractMatrix, g_param::Float64, n01_val::Number)
    truncation = size(n_eigenbasis, 1)
    g_array = ComplexF64[]
    
    # Loop over k to calculate transitions k -> k+1
    # If truncation is N, the max level is |N-1>. 
    # The last transition is |N-2> -> |N-1>.
    # So k runs from 0 to N-2.
    for k in 0:(truncation-2)
        
        # Map Quantum Numbers to Julia Indices
        # State |k>   -> Index k+1
        # State |k+1> -> Index k+2
        row_idx = k + 1
        col_idx = k + 2
        
        # Extract matrix element <k|n|k+1>
        n_k_kp1 = n_eigenbasis[row_idx, col_idx]
        
        # Apply formula from Image: g * (<k|n|k+1> / <0|n|1>)
        val = g_param * (n_k_kp1 / n01_val)
        
        push!(g_array, val)
    end
    
    return g_array
end

function get_interaction_operator(g_array::Vector{<:Number})
    # Create sparse matrix with g_array on the sub-diagonal (-1)
    return spdiagm(-1 => g_array)+ spdiagm(1 => conj.(g_array))
end
function get_H0_resonator_frame(p_sys, p_drive)
    N = length(p_sys.energy)
    
    # Calculate diagonal values: E_k - k*ω_r
    # Note: i is 1-based index, so k = i-1
    diag_vals = [p_sys.energy[i] - (i - 1) * p_drive.omega_r for i in 1:N]
    
    return Qobj(spdiagm(0 => diag_vals))
end



function fan_diagram(H0, g_array; max_photons=80)
    

    # 2. Define Sweep Range
    # We sweep |α|² (photon number) from 0 to max_photons
    n_points = 200
    n_bar_list = range(0, max_photons, length=n_points)
    
    # Prepare storage for eigenvalues
    dim = size(H0, 1)
    rot_eigenenergies = zeros(Float64, n_points, dim)
    
    # 3. Loop and Diagonalize
    for (i, n_bar) in enumerate(n_bar_list)
        # Calculate alpha magnitude (phase doesn't change eigenvalues)
        alpha_mag = sqrt(n_bar)
        A_op = get_interaction_operator(alpha_mag *g_array)
        # H_eff = H0 + alpha*A + alpha*A'
        # We assume alpha is real for the spectrum plot (phase = 0)
        H_total = H0.data + A_op
        # Diagonalize
        evals = eigvals(Matrix(H_total))
        rot_eigenenergies[i, :] = real.(evals)
    end
    return n_bar_list, rot_eigenenergies
end

function fan_diagram_D3(H0, g_array, alpha_list)
    
    # 2. Define Sweep Range
    n_bar_list = abs2.(alpha_list)
    
    # Prepare storage for eigenvalues
    dim = size(H0, 1)
    rot_eigenenergies = zeros(Float64, length(alpha_list), dim)
    
    # 3. Loop and Diagonalize
    for (i, alpha) in enumerate(alpha_list)
        g_all = alpha *g_array
        A_op = get_interaction_operator(g_all)
        # We assume alpha is real for the spectrum plot (phase = 0)
        H_total = H0.data +  A_op
        # Diagonalize
        evals = eigvals(Matrix(H_total))
        rot_eigenenergies[i, :] = real.(evals)
    end
    return n_bar_list, rot_eigenenergies
end

function fan_diagram_D5(H0, p_drive, g_array, alpha_list)
    # Storage
    dim = size(H0, 1)
    rot_eigenenergies = zeros(Float64, length(alpha_list), dim)
    n_bar_list = abs2.(alpha_list)

    for (i, alpha) in enumerate(alpha_list)
        # Reuse the helper function (t=0 for static spectrum)
        H_total = build_H_D5_matrix(H0, p_drive, g_array, alpha, 0.0)
        
        # Diagonalize
        evals = eigvals(Matrix(H_total))
        rot_eigenenergies[i, :] = real.(evals)
    end
    
    return n_bar_list, rot_eigenenergies
end

function build_H_D5_matrix( H0, p_drive, g_array, alpha_val, t)
    
    # 2. Parameters
    n_bar = abs2(alpha_val)
    
    # 3. Calculate Interaction Term
    # If n_bar is effectively 0, interaction is 0
    if n_bar < 1e-12
        return H0.data
    end

    # Calculate Phase: (α / |α|) * e^{i(ω_r - ω_d)t}
    detuning = p_drive.omega_r - p_drive.omega_d
    phase_factor = (alpha_val / sqrt(n_bar)) * exp(im * detuning * t)

    # Calculate Scaling: Re(sqrt(|α|² - k))
    k_range = 0:(length(g_array)-1)
    scaling = get_D5_coupling_strength_scaling.(k_range, n_bar)

    # Combine: g_{eff} = scaling * g * phase
    # We apply the phase here to the LOWER diagonal terms (|k+1><k|)
    interaction_vec = scaling .* g_array .* phase_factor

    # Build Matrix: H0 + LowerDiag + UpperDiag (Hermitian Conjugate)
    # Note: spdiagm creates a sparse matrix
    H_int = build_H_int_D5_matrix(g_array, p_drive, alpha_val, t)

    return H0.data + H_int
end

function get_D5_coupling_strength_scaling(k::Int, n_bar::Real)
    # Check if we have enough "photons" in the classical field
    if n_bar >= k
        return sqrt(n_bar - k)
    else
        # Cutoff: Transition is forbidden if field energy is too low
        return 0.0
    end
end

function build_H_int_D5_matrix( g_array, p_drive, alpha_val, t)
    
    # 2. Parameters
    n_bar = abs2(alpha_val)
    

    # Calculate Phase: (α / |α|) * e^{i(ω_r - ω_d)t}
    detuning = p_drive.omega_r - p_drive.omega_d
    phase_factor = (alpha_val / sqrt(n_bar)) * exp(im * detuning * t)

    # Calculate Scaling: Re(sqrt(|α|² - k))
    k_range = 0:(length(g_array)-1)
    scaling = get_D5_coupling_strength_scaling.(k_range, n_bar)

    # Combine: g_{eff} = scaling * g * phase
    # We apply the phase here to the LOWER diagonal terms (|k+1><k|)
    interaction_vec = scaling .* g_array .* phase_factor

    # Build Matrix: H0 + LowerDiag + UpperDiag (Hermitian Conjugate)
    # Note: spdiagm creates a sparse matrix
    H_int = get_interaction_operator(interaction_vec)

    return  H_int
end
function get_scalar_interaction_d5(k, alpha_val, p_drive, g_val, t)
    n_bar = abs2(alpha_val)
    
    # Handle the zero case to avoid division by zero
    if n_bar < 1e-9
        return 0.0 + 0.0im
    end

    # Match the logic from your vector function
    detuning = p_drive.omega_r - p_drive.omega_d
    phase_factor = (alpha_val / sqrt(n_bar)) * exp(im * detuning * t)
    
    # Calculate Scaling for just this k
    scaling = get_D5_coupling_strength_scaling(k, n_bar)
    
    return scaling * g_val * phase_factor
end
# 2. Define the Coefficient Factory (Returns the function `t -> value`)
function make_D5_coeff(k, alpha_func, p_drive, g_val)
    return (p, t) -> begin
        alpha_val = alpha_func(t)
        return get_scalar_interaction_d5(k, alpha_val, p_drive, g_val, t)
    end
end

# 3. Define the Conjugate Factory
function make_D5_coeff_conj(k, alpha_func, p_drive, g_val)
    return (p, t) -> begin
        alpha_val = alpha_func(t)
        val = get_scalar_interaction_d5(k, alpha_val, p_drive, g_val, t)
        return conj(val) # Return complex conjugate
    end
end

function generate_fig7c_data(p_sys, p_drive, g_array, alpha_func, tlist)
    N = length(p_sys.energy)
    
    # A. Build Static Diagonal Part (Resonator Frame)
    # H0 = Σ (E_k - k*ω_r)|k><k|
    diag_energies = [p_sys.energy[i] - (i - 1) * p_drive.omega_r for i in 1:N]
    H0 = Qobj(spdiagm(0 => diag_energies))

    # B. Build Time-Dependent Terms List
    # We must treat every k->k+1 transition as a separate "drive" term
    # because each one turns on at a different time (when |α|² > k).
    
    H_list = Any[H0] # Start with static part
    
    for k in 0:(N-2)
        # 1. The Operator: |k+1><k| (just the projector, no g yet)
        # Julia indices: |k> is k+1, |k+1> is k+2
        row = k + 2
        col = k + 1
        
        # Create sparse matrix for just this one transition
        Op = Qobj(sparse([row], [col], [1.0 + 0im], N, N))
        
        # 2. The Coefficient Function
        g_val = g_array[k+1]
        
        # Create the specific functions for this k
        coeff     = make_D5_coeff(k, alpha_func, p_drive, g_val)
        coeff_dag = make_D5_coeff_conj(k, alpha_func, p_drive, g_val)
        
        # 3. Add to list: term and its Hermitian conjugate
        push!(H_list, (Op, coeff))
        push!(H_list, (Op', coeff_dag))
    end
    
    # C. Run Simulation (sesolve accepts the List format!)
    psi0 = basis(N, 0)
    sol = sesolve(Tuple(H_list), psi0, tlist, progress_bar=true)

    # --- D. Post-Process: Project onto Instantaneous Eigenstates ---
    # THIS is the part we shorten using the helper function
    
    n_steps = length(tlist)
    populations = zeros(Float64, n_steps, N)
    n_bar_t = zeros(Float64, n_steps)

    for i in 1:n_steps
        t = tlist[i]
        alpha_val = alpha_func(t)
        n_bar_t[i] = abs2(alpha_val)
        
        # 1. Get H(t) using the shared helper function
        # This replaces the entire "Sum up all dynamic parts" loop
        H_matrix = build_H_D5_matrix(H0, p_drive, g_array, alpha_val, t)

        # 2. Diagonalize
        evals_t, evecs_t = eigen(Matrix(H_matrix))

        # 3. Project state
        psi_t = sol.states[i].data
        for k in 1:N
            overlap = dot(evecs_t[:, k], psi_t)
            populations[i, k] = abs2(overlap)
        end
    end

    return n_bar_t, populations
end

