using QuantumToolbox, SparseArrays, LinearAlgebra

# ==============================================================================
# 1. CORE MATH & PHYSICS TOOLS
# ==============================================================================


function rotate_state_vec(psi_vec::Vector, phase, dim)
    # Optimized: Rotates a raw vector without creating Qobj overhead
    # |ψ_rot> = U |ψ_lab>
    # Since U is diagonal, this is just element-wise multiplication
    phases = [exp(1im * (k-1) * phase) for k in 1:dim]
    return psi_vec .* phases
end

function lab_to_driving_frame(H_static, omega_d)
    vals_static = diag(H_static.data) # Assuming H_static is diagonal
    dim = size(H_static,1)
    N_diag = 0:dim-1
    H_rot_static_data = Diagonal(vals_static .- (omega_d .* N_diag))
    
    return H_rot_static_data
end
# ==============================================================================
# 2. DRESSED STATE SOLVER (Low Level)
# ==============================================================================

function get_RWA_dressed_states(H_static_data, H_drive_data, drive_val, vecs_prev)
    """
    Calculates instantaneous eigenstates of the Rotating Frame Hamiltonian.
    Includes 'Adiabatic Tracking' to prevent label swapping/jumps.
    """
    dim = size(H_static_data, 1)
    
    # 1. Build Instantaneous Hamiltonian (in RWA)
    # H_rot = (H_static - w*N) + A(t)/2 * H_drive
    # We assume H_static_data is already shifted by -w*N (passed in pre-calculated) for speed
    H_inst = H_static_data + (0.5 * drive_val) * H_drive_data
    
    # 2. Diagonalize (Returns states sorted by ENERGY)
    vals, vecs = eigen(H_inst) # Using LinearAlgebra.eigen on Matrix data
    
    # 3. SORTING ALGORITHM (Adiabatic Tracking)
    p = zeros(Int, dim)
    
    if vecs_prev === nothing
        # MODE A: First Step -> Sort by BARE BASIS
        # Find which eigenstate looks most like |0>, |1>, etc.
        for k in 1:dim
            p[k] = argmax(abs.(vecs[k, :]))
        end
    else
        # MODE B: Tracking -> Sort by OVERLAP with PREVIOUS STEP
        # For each old state k, find new state j that matches it best
        overlaps = abs.(vecs' * vecs_prev)
        for k in 1:dim
            p[k] = argmax(overlaps[:, k])
        end
    end
    
    # Return sorted matrix
    return vecs[:, p]
end

# ==============================================================================
# 3. TRAJECTORY ANALYZER (High Level)
# ==============================================================================

function analyze_adiabatic_evolution(sol, H_static, H_drive, params, amp_func)
    """
    Takes a simulation result (sol) and reconstructs the Dressed State Populations
    using adiabatic tracking to ensure smooth lines (no jumps).
    """
    n_steps = length(sol.states) 
    t_list = sol.times[1:n_steps] # Truncate time list to match states

    dim = size(H_static, 1)
    omega_d = params.omega_d
    # Pre-calculate the static part of rotating frame Hamiltonian: (H_lab - w*N)
    # This saves us from subtracting diagonal matrices 10,000 times
    H_rot_static_data = lab_to_driving_frame(H_static, omega_d)
    
    # Pre-calculate RWA Drive (Masking counter-rotating terms)
    # Keep only |j-k| = 1
    H_rwa_drive_data = get_diagonal_elements(H_drive,1)
    
    # Storage
    pop_dressed = zeros(Float64, n_steps, dim)
    vecs_prev = nothing
    
    for i in 1:n_steps
        t = t_list[i]
        
        # 1. Get Drive Amplitude at this time
        val = amp_func(params, t)
        
        # 2. Get Sorted Dressed States
        vecs_curr = get_RWA_dressed_states(H_rot_static_data, H_rwa_drive_data, val, vecs_prev)
        
        # 3. Rotate State (Lab -> Rotating Frame)
        psi_lab_vec = sol.states[i].data
        phase = omega_d * t
        psi_rot_vec = rotate_state_vec(psi_lab_vec, phase, dim)
        
        # 4. Project
        for k in 1:dim
            # Dot product: DressedState_k' * State_Rot
            pop_dressed[i, k] = abs2(dot(vecs_curr[:, k], psi_rot_vec))
        end
        
        # 5. Update History
        vecs_prev = vecs_curr
    end
    
    return pop_dressed
end

# ==============================================================================
# 4. SIMULATION HELPERS
# ==============================================================================


function lab_frame_simulation(H_static, H_drive, initial_state, t_list, params, amp_func)
    # Define time-dependent coeff
    coeff(p, t) = amp_func(p, t) * cos(p.omega_d * t)
    
    H_driving = QobjEvo(H_drive, coeff)
    
    # Solve
    # We pass 'params' here so the solver passes it to 'coeff'
    sol = sesolve(H_static + H_driving, initial_state, t_list, params=params, progress_bar=false,maxiters=1e7)
    return sol
end

function rwa_simulation(H_static, H_drive, initial_state, t_list, params, amp_func)
    # Assume input in lab frame
    # Define time-dependent coeff
    coeff(p, t) = amp_func(p, t)
    H_rwa_couple = get_diagonal_elements(H_drive,1)
    omega_d = params.omega_d
    H_rot_static_data  = lab_to_driving_frame(H_static, omega_d)
    H_rwa_driving = QobjEvo(H_rwa_couple, coeff)
    
    # Solve
    # We pass 'params' here so the solver passes it to 'coeff'
    sol = sesolve(H_rot_static_data + H_rwa_driving, initial_state, t_list, params=params, progress_bar=false,maxiters=1e7)
    return sol
end