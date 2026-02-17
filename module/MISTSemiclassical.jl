using QuantumToolbox, SparseArrays, LinearAlgebra

function floquet_frame_operator(phase, dim)
    phase_list  = [exp(1im * (k-1) * phase ) for k in 1:dim]
    return Qobj(Diagonal(phase_list))
end

function rotate_state(psi_lab, phase)
    dim = size(psi_lab, 1)
    U_rot = floquet_frame_operator(phase, dim)
    return U_rot * psi_lab
end

function get_RWA_dressed_states(H_lab_static, H_lab_drive, drive_coeff, omega_d; vecs_prev=nothing)
    
    # 1. Build Hamiltonian
    dim = size(H_lab_static, 1)
    N_level_op_data = Diagonal(ComplexF64.(0:dim-1))
    
    H_rot_data = H_lab_static.data - omega_d * N_level_op_data + 
                 (0.5 * drive_coeff) * H_lab_drive.data

    # 2. Diagonalize (Returns states sorted by ENERGY)
    vals, vecs = eigen(Matrix(H_rot_data))
    
    # --- 3. SORTING ALGORITHM ---
    p = zeros(Int, dim)
    
    if vecs_prev === nothing
        # MODE A: First Step -> Sort by BARE BASIS (Identity)
        # This initializes the labels correctly at t=0
        for k in 1:dim
            p[k] = argmax(abs.(vecs[k, :]))
        end
    else
        # MODE B: Tracking -> Sort by PREVIOUS VECTORS
        # For each old state k, find the new state j that is closest to it
        
        # Calculate overlap matrix |<new_j | old_k>|
        # rows = new states, cols = old states
        overlaps = abs.(vecs' * vecs_prev)
        
        for k in 1:dim
            # Find the new vector (row index) that matches old vector k (col index)
            p[k] = argmax(overlaps[:, k])
        end
    end
    
    # Apply sorting
    vecs_sorted = vecs[:, p]
    
    # Return Matrix (easier for tracking) or convert to Qobj if needed
    return vecs_sorted
end

function get_coeff_RWA_dressed_states(psi_lab, H_lab_static, H_lab_drive, drive_coeff, omega_d, t)
    phase = omega_d * t
    
    # A. Rotate Lab State
    psi_rot = rotate_state(psi_lab, phase)

    # B. Get SORTED Dressed States
    # Now phi_rot[1] is always "Ground-like", phi_rot[2] is "Excited-like"
    phi_rot = get_RWA_dressed_states(H_lab_static, H_lab_drive, drive_coeff, omega_d)

    # C. Project
    dressed_coeff = zeros(ComplexF64, length(phi_rot))
    for k in 1:length(phi_rot)
        dressed_coeff[k] = dot(phi_rot[k], psi_rot)
    end
    
    return dressed_coeff
end


function transmon_energy_basis(Ec, Ej, ng, n_charge_cut, n_energy_cut)
    H_charge_basis, n_charge_charge_basis, cos_phi_charge_basis = build_transmon_hamiltonian(Ec, Ej, ng, n_charge_cut)
    λ_charge_basis, ψ_charge_basis, U_charge_basis = eigenstates(H_charge_basis)

    
    H_energybasis = Qobj(diagm(λ_charge_basis[1:n_energy_cut]))
    # For a diagonal matrix, eigenstates are standard basis vectors

    U_trunc = U_charge_basis[:, 1:n_energy_cut]
    n_charge_energybasis = Qobj(U_trunc' * n_charge_charge_basis.data * U_trunc)
    cos_phi_energybasis = Qobj(U_trunc' * cos_phi_charge_basis.data * U_trunc)

    n_charge = n_charge_energybasis

    return H_energybasis, n_charge, cos_phi_energybasis
end


function get_sol_driving(H_energybasis, n_charge_energybasis, initial_state, td_params, time_stop)

    T_period = 2π / td_params.omega_d
    t_list = range(1, step=T_period*10, stop=time_stop)


    H_static = H_energybasis

    H_drive = n_charge_energybasis*1.0 # Ensure it's a Qobj with correct type


    amp_func(p, t) = p.A * (1 - exp(-p.kappa * t / 2)) 

    # Time-dependent coefficient function
    coeff_func(p, t) = amp_func(p, t) *cos(p.omega_d * t)

    # Create time-dependent Hamiltonian in QuantumToolbox.jl format using tuple syntax
    # H(t) = H_static + coeff_func(t) * H_drive
    H_time_dep = QobjEvo(H_drive, coeff_func)


    # Solve time-dependent Schrödinger equation for ground state initial condition
    println("\n=== Solving for ground state initial condition ===")
    sol = sesolve(H_static+H_time_dep, initial_state, t_list; params=td_params)
    return sol
end 