
using QuantumToolbox, SparseArrays, LinearAlgebra



function floquet_frame_operator( phase, dim)

    phase_list  = [exp(1im * (k-1) * phase ) for k in 1:dim]
    U_rot   = Qobj(Diagonal(phase_list))

    return U_rot
end

function rotate_state(psi_lab, phase )

    dim = size(psi_lab, 1)
    U_rot = floquet_frame_operator(phase, dim)
    psi_rot = U_rot * psi_lab

    return psi_rot
end


function get_RWA_dressed_states( H_lab_static, H_lab_drive, drive_coeff, omega_d )

    H_rot_static = H_lab_static - omega_d * N_level_op

    # B. Construct Instantaneous Hamiltonian
    H_rot = H_rot_static +  (0.5*drive_coeff) * H_lab_drive
    # H_inst = H_rot_static +  val * H_drive

    # C. Diagonalize
    # vals are sorted from lowest to highest energy (most negative to most positive)
    vals, vecs = eigenstates(H_rot)
    
    return vecs

end

function get_coeff_RWA_dressed_states( psi_lab, H_lab_static, H_lab_drive, drive_coeff, omega_d, t)
    phase = omega_d * t
    # A. Rotate the State
    psi_rot = rotate_state(psi_lab, phase)

    # B. Get dressed State
    phi_rot = get_RWA_dressed_states(H_lab_static, H_lab_drive, drive_coeff, omega_d)
    # H_inst = H_rot_static +  val * H_drive


    dressed_coeff = zeros(Float64, length(phi_rot))

    # D. Project onto ALL dressed states
    for k in 1:length(phi_rot)
        # Calculate overlap with k-th dressed state
        # vecs[k] is the k-th eigenvector
        # pop_dressed_all[i, k] = abs2(dot(vecs[k], psi_rot))
        dressed_coeff[k] = dot(phi_rot[k], psi_rot)

    end
end