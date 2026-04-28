module MISTSemiclassical

    using QuantumToolbox, LinearAlgebra, SparseArrays

    export lab_frame_simulation, rwa_simulation
    export analyze_adiabatic_evolution, analyze_floquet_evolution, get_RWA_dressed_states
    export photon_to_drive_coeff, drive_coeff_to_photon
    export get_diagonal_elements
    export dispersive_term, dispersive_shift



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

    function analyze_adiabatic_evolution(sol, H_static, H_drive, coupling, drive, alpha_func; lab_sol=true)
        """
        Takes a simulation result (sol) and reconstructs the Dressed State Populations
        using adiabatic tracking to ensure smooth lines (no jumps).

        alpha_func(t) should return the complex coherent field amplitude α(t).
        """
        n_steps = length(sol.states) 
        t_list = sol.times[1:n_steps] # Truncate time list to match states

        dim = size(H_static, 1)
        omega_d = drive.omega_d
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
            val = abs(alpha_func(t))*2*coupling.g
            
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
    # 3b. FLOQUET TRAJECTORY ANALYZER
    # ==============================================================================

    function analyze_floquet_evolution(sol, drive, tracked_modes, amp_d_grid, coupling, alpha_func)
        """
        Reconstruct dressed state populations using pre-computed Floquet modes.

        Projects the simulation state onto Floquet modes from
        Floquet.track_eigenvalues_propagator. The tracked_modes are computed on
        a uniform amplitude grid (amp_d_grid), and at each time step the correct
        mode set is selected by finding the nearest grid point to the current
        drive amplitude amp_d(t) = |α(t)| × 2g.

        Arguments:
        - sol: Simulation result (from sesolve)
        - drive: DrivingPhyParams (.omega_d)
        - tracked_modes: From track_eigenvalues_propagator on a linear grid.
                         tracked_modes[i][k] = k-th tracked mode at amp_d_grid[i]
        - amp_d_grid: The linear amplitude grid used to compute tracked_modes
        - coupling: TransmonResonatorPhyParams (.g)
        - alpha_func: Function α(t) returning the complex coherent field amplitude
        - lab_sol: If true, rotate state from lab frame to driving frame

        Returns:
        - pop_dressed: Matrix [n_steps × n_modes] of dressed populations
        """
        n_steps = length(sol.states)
        t_list = sol.times[1:n_steps]

        dim = length(tracked_modes[1][1].data)
        n_modes = length(tracked_modes[1])
        omega_d = drive.omega_d

        pop_dressed = zeros(Float64, n_steps, n_modes)

        for i in 1:n_steps
            t = t_list[i]

            # 1. Compute current drive amplitude and find nearest grid index
            amp_d_now = abs(alpha_func(t)) * 2 * coupling.g
            idx = argmin(abs.(collect(amp_d_grid) .- amp_d_now))
            modes = tracked_modes[idx]

            # 2. Get state vector (optionally rotate to driving frame)
            psi_vec = sol.states[i].data

            # 3. Project onto Floquet modes
            for k in 1:n_modes
                pop_dressed[i, k] = abs2(dot(modes[k].data, psi_vec))
            end
        end

        return pop_dressed
    end

    # ==============================================================================
    # 4. SIMULATION HELPERS
    # ==============================================================================


    function lab_frame_simulation(H_static, charge_op, initial_state, t_list, coupling, drive, alpha_func)
        # alpha_func(t) returns complex coherent field amplitude α(t)
        params = (omega_d = drive.omega_d, g = coupling.g)
        coeff(p, t) = abs(alpha_func(t)) * cos(p.omega_d * t) * (2 * p.g)
        
        H_driving = QobjEvo(charge_op, coeff)
        
        sol = sesolve(H_static + H_driving, initial_state, t_list, params=params, progress_bar=false, maxiters=1e7)
        return sol
    end

    function rwa_simulation(H_static, charge_op, initial_state, t_list, coupling, drive, alpha_func)
        # alpha_func(t) returns complex coherent field amplitude α(t)
        params = (omega_d = drive.omega_d, g = coupling.g)
        coeff = (p, t) -> 0.5 * abs(alpha_func(t)) * (2 * p.g)
        @show coeff(params, t_list[end])
        H_rwa_couple = get_diagonal_elements(charge_op, 1)
        H_rot_static  = Qobj(lab_to_driving_frame(H_static, drive.omega_d))
        H_rwa_driving = QobjEvo(H_rwa_couple, coeff)
        
        sol = sesolve(H_rot_static + H_rwa_driving, initial_state, t_list, params=params, progress_bar=false, maxiters=1e7)
        return sol
    end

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

      """
        get_diagonal_elements(n_charge_energybasis, i)

    Extract the i-th diagonal offset as a matrix with only those elements preserved.
    All other elements are set to zero.
    - i=0: main diagonal only
    - i=1: first superdiagonal only  
    - i=2: second superdiagonal only
    - etc.

    Arguments:
    - n_charge_energybasis: n×n matrix (can be Qobj or regular matrix)
    - i: diagonal offset (non-negative integer)

    Returns:
    - Matrix with only the i-th diagonal elements, rest are zeros
    """
    function get_diagonal_elements(n_charge_energybasis, i::Int)
        # Handle both Qobj and regular matrices
        if isa(n_charge_energybasis, Qobj)
            matrix = n_charge_energybasis.data
        else
            matrix = n_charge_energybasis
        end
        
        # Create a zero matrix of the same size
        result = zeros(eltype(matrix), size(matrix))
        
        # Extract the i-th diagonal and place it in the result matrix
        sdiag_elements = diag(matrix, i)
        sdiag_elements_d = diag(matrix, -i)
        # Fill the i-th diagonal of the result matrix
        for j in 1:length(sdiag_elements)
            result[j, j+i] = sdiag_elements[j]
            result[j+i, j] = sdiag_elements_d[j]
        end
        
        # Return as same type as input (Qobj or regular matrix)
        if isa(n_charge_energybasis, Qobj)
            return Qobj(result)
        else
            return result
        end
    end

    """
        dispersive_term(λ, n_charge, i, j, omega)

    Compute the dispersive coupling term:
        ω_ij * |n_charge[i,j]|² / (ω² - ω_ij²)
    where ω_ij = λ[j] - λ[i].
    """
    function dispersive_term(λ, n_charge, i::Int, j::Int, omega::Real, g::Real)
        ω_ij = λ[j] - λ[i]
        return 2*ω_ij * abs2(g* n_charge[i, j]) / (omega^2 - ω_ij^2)
    end

    """
        dispersive_shift(λ, n_charge, i, omega)

    Sum the dispersive coupling term over all j ≠ i:
        Σ_j  ω_ij * |n_charge[i,j]|² / (ω² - ω_ij²)
    """
    function dispersive_shift(λ, n_charge, i::Int, omega::Real, g::Real)
        return sum(dispersive_term(λ, n_charge, i, j, omega, g) for j in 1:length(λ))
    end



end