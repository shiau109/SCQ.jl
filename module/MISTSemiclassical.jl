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


# function get_RWA_coupling_matrix_google( charge_op, g, alpha, phase )
#     n_ref = charge_op.data[1, 2]
#     # Handle both Qobj and regular matrices
#     if isa(charge_op, Qobj)
#         matrix = charge_op.data
#     else
#         matrix = charge_op
#     end
    
#     # Create a zero matrix of the same size
#     result = zeros(eltype(matrix), size(matrix))

#     N = size(charge_op, 1)
#     norm_factor = n_ref*g*exp(im*phase)*alpha/abs(alpha)

#     for k in 0:(N-2)
#         scaling = real(sqrt(abs2(alpha) - k))
#         result[k, k+i] = matrix[k, k+i]*norm_factor*scaling
#         result[k+i, k] = matrix[k+i, k]*norm_factor*scaling
#     end
#     return result

function get_RWA_dressed_states(H_static_data, charge_op, q_drive_val, vecs_prev)
    """
    Calculates instantaneous eigenstates of the Rotating Frame Hamiltonian.
    Includes 'Adiabatic Tracking' to prevent label swapping/jumps.
    """
    dim = size(H_static_data, 1)
    
    # 1. Build Instantaneous Hamiltonian (in RWA)
    # H_rot = (H_static - w*N) + A(t)/2 * H_drive
    # We assume H_static_data is already shifted by -w*N (passed in pre-calculated) for speed
    H_inst = H_static_data + (0.5 * q_drive_val) * charge_op
    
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

function analyze_adiabatic_evolution(sol, H_static, H_drive, params, alpha_func; lab_sol=true)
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
    H_rwa_drive_data = get_diagonal_elements(H_drive,1).data 
    
    # Storage
    pop_dressed = zeros(Float64, n_steps, dim)
    vecs_prev = nothing
    
    for i in 1:n_steps
        t = t_list[i]
        
        # 1. Get Drive Amplitude at this time
        val = abs(alpha_func(params, t))*2*params.g
        
        # 2. Get Sorted Dressed States
        vecs_curr = get_RWA_dressed_states(H_rot_static_data, H_rwa_drive_data, val, vecs_prev)
        
        # 3. Rotate State (Lab -> Rotating Frame)
        if lab_sol
            psi_lab_vec = sol.states[i].data
            phase = omega_d * t
            psi_rot_vec = rotate_state_vec(psi_lab_vec, phase, dim)
        else
            # Assume the solution is already in the rotating frame
            psi_rot_vec = sol.states[i].data
        end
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


function lab_frame_simulation(H_static, charge_op, initial_state, t_list, params, alpha_func)
    # Define time-dependent coeff
    coeff(p, t) = abs(alpha_func(p, t)) * cos(p.omega_d * t) *(2*params.g)
    
    H_driving = QobjEvo(charge_op, coeff)
    
    # Solve
    # We pass 'params' here so the solver passes it to 'coeff'
    sol = sesolve(H_static + H_driving, initial_state, t_list, params=params, progress_bar=false,maxiters=1e7)
    return sol
end

function rwa_simulation(H_static, charge_op, initial_state, t_list, params, alpha_func)
    # Assume input in lab frame
    # Define time-dependent coeff
    
    coeff = (p, t) -> 0.5 * abs(alpha_func(p, t)) *(2*params.g)
    @show coeff(params, t_list[end])
    H_rwa_couple = get_diagonal_elements(charge_op,1)
    omega_d = params.omega_d
    H_rot_static  = Qobj(lab_to_driving_frame(H_static, omega_d))
    H_rwa_driving = QobjEvo(H_rwa_couple, coeff)
    
    # Solve
    # We pass 'params' here so the solver passes it to 'coeff'
    sol = sesolve(H_rot_static + H_rwa_driving, initial_state, t_list, params=params, progress_bar=false,maxiters=1e7)
    return sol
end

# function rwa_simulation_google(H_static, charge_op, initial_state, t_list, params, alpha_func)
#     # Assume input in lab frame
#     # Define time-dependent coeff
#     N = size(H_static, 1)
#     H_rot_static  = Qobj(lab_to_driving_frame(H_static, omega_d))

#     # 1. Start with the static Hamiltonian (Assuming it is ALREADY in the drive frame)
#     H_list = Any[H_rot_static] 
#     n_ref = charge_op.data[1, 2]
#     @show n_ref, params.g
#     for k in 0:(N-2)
#         row = k + 2
#         col = k + 1
        
#         # 2. Operator is strictly the unit projector
#         Op = Qobj(sparse([row], [col], [1.0 + 0im], N, N))
        
#         # 3. Extract the physical matrix element <k+1 | n | k> from H_drive
#         n_matrix_element = charge_op.data[row, col]
        
#         # 4. Define the time-dependent coefficient inline
#         # Note: We absorb the factor of 0.5 for RWA here!
#         coeff = (p, t) -> begin
#             alpha_val = alpha_func(p, t) # Must return coherent state amplitude
#             n_bar = abs2(alpha_val)
            
#             if n_bar >= k
#                 scaling = real(sqrt(n_bar - k))
#                 # No detuning phase needed if H_static is already in drive frame
#                 # phase = (alpha_val / sqrt(n_bar)) 
                
#                 # 0.5 (RWA) * Scaling * physical_dipole * phase
#                 return scaling * n_matrix_element /n_ref*params.g #* phase 
#             else
#                 return 0.0 + 0.0im
#             end
#         end
        
#         coeff_dag = (p, t) -> conj(coeff(p, t))
#         @show coeff(params, t_list[end])
#         # 5. Add to list
#         push!(H_list, (Op, coeff))
#         push!(H_list, (Op', coeff_dag))
#     end
    
#     # 6. Solve
#     sol = sesolve(Tuple(H_list), initial_state, t_list, params=params, progress_bar=false, maxiters=1e7)
#     return sol
# end

function photon_to_drive_coeff(n_photon, g)
    # Convert photon number to drive coefficient
    return 2 * g * sqrt(n_photon)
end

"""
    amp_to_photon(A::Float64, g::Float64)

Convert amplitude to photon number.

# Arguments
- `A`: Amplitude
- `g`: Coupling strength
"""
function drive_coeff_to_photon(A_q::Float64, g::Float64)
    return (A_q/(2*g))^2
end


function photon_to_resonator_drive_amp(n_photon, kappa)
    # Convert photon number to drive amplitude for resonator
    return sqrt(n_photon) * kappa / 2
end

function resonator_drive_amp_to_photon(A_r::Float64, kappa::Float64)
    # Convert drive amplitude for resonator to photon number
    return (2 * A_r / kappa)^2
end