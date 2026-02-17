using QuantumToolbox, SparseArrays, LinearAlgebra

function floquet_frame_operator(phase, dim)
    # This creates the operator U = exp(i * phase * N)
    # Used to transform state |ψ_rot> = U |ψ_lab>
    phase_list  = [exp(1im * (k-1) * phase ) for k in 1:dim]
    U_rot   = Qobj(Diagonal(phase_list))
    return U_rot
end

function rotate_state(psi_lab, phase)
    # Get dimension from the quantum object
    dim = size(psi_lab, 1)
    U_rot = floquet_frame_operator(phase, dim)
    psi_rot = U_rot * psi_lab
    return psi_rot
end

# NOTE: You must pass N_level_op or construct it inside, otherwise it errors!
function get_RWA_dressed_states(H_lab_static, H_lab_drive, drive_coeff, omega_d)

    N_level_op = Qobj(Diagonal(ComplexF64.(0:size(H_lab_static, 1)-1)))
    # 1. Shift Energies (Transformation to Rotating Frame)
    H_rot_static = H_lab_static - omega_d * N_level_op

    # 2. Add Drive (RWA)
    # CRITICAL: H_lab_drive here should be the "RWA masked" version (n_rwa)
    # If you pass the full charge operator n, you are including counter-rotating terms!
    H_rot = H_rot_static + (0.5 * drive_coeff) * H_lab_drive

    # 3. Diagonalize
    vals, vecs = eigenstates(H_rot)
    
    return vecs
end

function get_coeff_RWA_dressed_states(psi_lab, H_lab_static, H_lab_drive, drive_coeff, omega_d, t)
    # Calculate phase for this time step
    phase = omega_d * t
    
    # A. Rotate the State
    psi_rot = rotate_state(psi_lab, phase)

    # B. Get dressed States (Pass N_level_op!)
    phi_rot = get_RWA_dressed_states(H_lab_static, H_lab_drive, drive_coeff, omega_d)

    # C. Prepare Output Array
    # FIX: Must be ComplexF64 to store amplitudes (dot products)
    dressed_coeff = zeros(ComplexF64, length(phi_rot))

    # D. Project
    for k in 1:length(phi_rot)
        # Calculate overlap (Complex amplitude)
        dressed_coeff[k] = dot(phi_rot[k], psi_rot)
    end
    
    # FIX: Explicitly return the result
    return dressed_coeff
end