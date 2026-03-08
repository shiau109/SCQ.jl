
module Floquet

    using QuantumToolbox, SparseArrays, LinearAlgebra

    export FloquetPhyParams, FloquetSimParams
    export build_floquet_hamiltonian, bare_floquet_mapping, track_eigenvalues

    # Define what a MISTSemiclassical needs, with sensible defaults
    Base.@kwdef struct FloquetPhyParams
        omega_d::Float64 = 0.1
        amp_d::Float64 = 0.1
    end

    # Define what a MISTSemiclassical needs, with sensible defaults
    Base.@kwdef struct FloquetSimParams
        M_floquet::Int = 5
    end


function build_floquet_hamiltonian(H_cpb, n_charge, phys::FloquetPhyParams, sim::FloquetSimParams; verbose=false)        """
        Build Floquet Hamiltonian using systematic Kronecker product approach
        
        Parameters:
        - H_cpb: Cooper pair box Hamiltonian 
        - n_charge: Charge operator
        - omega_d: Drive frequency
        - amp_d: Drive amplitude  
        - M_floquet: Number of Floquet replicas (-M to M)
        - verbose: Print construction details
        
        Returns:
        - H_floquet: Full Floquet Hamiltonian
        - eigenvalues: Sorted eigenvalues
        """
        
        I_dim = sim.M_floquet * 2 + 1  # Total number of Floquet replicas
        verbose && println("Number of Floquet replicas: ", I_dim)
        
        # Step 1: Create 1D array from -M_floquet to M_floquet
        floquet_indices = collect(-sim.M_floquet:sim.M_floquet)
        verbose && println("Floquet indices: ", floquet_indices)
        
        # Step 2: Times the 1D array by omega_d
        floquet_energies = floquet_indices * phys.omega_d
        verbose && println("Floquet energies: ", floquet_energies ./ (2π), " GHz")
        
        # Step 3: Make this 1D array into a diagonal matrix FS
        FS = Qobj(diagm(floquet_energies))
        verbose && println("FS dimensions: ", size(FS))
        
        # Step 4: Kron FS with identity (same dim as H_cpb) -> FS_full
        H_dim = size(H_cpb, 1)
        I_H = qeye(H_dim)
        FS_full = tensor(FS, I_H)  # FS ⊗ I_H
        verbose && println("FS_full dimensions: ", size(FS_full))
        
        # Step 5: Kron identity (same dim as FS) with H_cpb -> H_cpb_full  
        I_FS = qeye(I_dim)
        H_cpb_full = tensor(I_FS, H_cpb)  # I_FS ⊗ H_cpb
        verbose && println("H_cpb_full dimensions: ", size(H_cpb_full))
        
        # Step 6: Add coupling between Floquet replicas (drive term)
        coupling_matrix = diagm(1 => ones(I_dim-1),   # Super-diagonal: a_i,i+1 = 1
                                -1 => ones(I_dim-1))   # Sub-diagonal: a_i+1,i = 1
        floquet_n_charge = Qobj(coupling_matrix) * phys.amp_d/2
        n_charge_full = tensor(floquet_n_charge, n_charge)
        
        # Step 7: Sum all terms
        H_floquet = H_cpb_full + FS_full + n_charge_full
        verbose && println("H_floquet dimensions: ", size(H_floquet))
        verbose && println("H_floquet dims: ", H_floquet.dims)
        
        
        return H_floquet
    end


    function bare_floquet_mapping(H_system, n_charge_op, omega_d, M_floquet; verbose=false)
        """
        Analyze Floquet state mapping for any Hamiltonian system
        
        Parameters:
        - H_system: System Hamiltonian (H_cpb or H_diag)
        - n_charge_op: Charge operator in appropriate basis (n_charge or n_charge_energybasis)
        - omega_d: Drive frequency
        - M_floquet: Number of Floquet replicas
        - verbose: Print details
        
        Returns:
        - cpb_to_floquet_idx: Mapping from system states to Floquet states
        - cpb_to_floquet_fidelity: Fidelity of the mapping
        - fidelity_matrix: Full fidelity matrix
        - λ_fbare: Bare Floquet eigenvalues
        - ψ_fbare: Bare Floquet eigenstates
        """
        
        # Build bare Floquet Hamiltonian (amp_d=0 for bare states)
        H_floquet_fbare = build_floquet_hamiltonian(H_system, n_charge_op,
            FloquetPhyParams(omega_d=omega_d, amp_d=0.0),
            FloquetSimParams(M_floquet=M_floquet), verbose=verbose)
        
        # Get eigenstates
        λ_fbare, ψ_fbare = eigenstates(H_floquet_fbare)
        
        # Determine system size
        n_system_states = size(H_system, 1)
        n_fbare_states = length(ψ_fbare)
        
        # Create system basis states (for diagonal H, these are just basis vectors)
        if isa(H_system.data, Diagonal) || isdiag(H_system.data)
            ψ_system_basis = [basis(n_system_states, i-1) for i in 1:n_system_states]
            println("Using diagonal system - created basis states")
        else
            # For non-diagonal systems, would need actual eigenstates
            λ_sys, ψ_system_basis = eigenstates(H_system)
            println("Using non-diagonal system - computed eigenstates")
        end
        
        # Create fidelity matrix
        fidelity_matrix = zeros(n_system_states, n_fbare_states)
        
        verbose && println("\\nCalculating fidelities between system and Floquet states...")
        
        for i in 1:n_system_states
            for j in 1:n_fbare_states
                # Reshape Floquet state and extract central component
                ψ_data = ψ_fbare[j].data
                ψ_matrix = reshape(ψ_data, n_system_states, M_floquet*2+1)
                ψ_center = ψ_matrix[:, M_floquet + 1]  # Central m=0 replica
                
                # Calculate overlap
                overlap = abs(dot(ψ_system_basis[i].data, ψ_center))^2
                fidelity_matrix[i, j] = overlap
            end
        end
        
        # Find best mappings
        cpb_to_floquet_idx = zeros(Int, n_system_states)
        cpb_to_floquet_fidelity = zeros(n_system_states)
        
        for i in 1:n_system_states
            max_fidelity, best_j = findmax(fidelity_matrix[i, :])
            cpb_to_floquet_idx[i] = best_j
            cpb_to_floquet_fidelity[i] = max_fidelity
        end
        
        # Print mapping results
        if verbose
            println("\\n=== State Mapping Results ===")
            println("System Index | Floquet Index | Fidelity")
            println("-------------|---------------|----------")
            for i in 1:min(10, n_system_states)  # Show first 10 states
                println("     $i      |       $(cpb_to_floquet_idx[i])       | $(round(cpb_to_floquet_fidelity[i], digits=4))")
            end
        end
        
        return cpb_to_floquet_idx, cpb_to_floquet_fidelity, fidelity_matrix, λ_fbare, ψ_fbare
    end

    function track_eigenvalues(H_system, n_charge_op, omega_d, amp_d_list, M_floquet, initial_mapping; verbose=false)
        """
        Track eigenvalue evolution for any Hamiltonian system
        
        Parameters:
        - H_system: System Hamiltonian
        - n_charge_op: Charge operator in appropriate basis
        - omega_d: Drive frequency  
        - amp_d_list: Array of drive amplitudes
        - M_floquet: Number of Floquet replicas
        - initial_mapping: Initial state indices from bare_floquet_mapping
        - verbose: Print progress
        
        Returns:
        - eigenvals_matrix: Tracked eigenvalues vs drive amplitude
        - final_state_indices: Final state mapping
        """
        
        n_states_track = length(initial_mapping)
        eigenvals_matrix = zeros(length(amp_d_list), n_states_track)
        
        # Initialize tracking
        current_state_indices = copy(initial_mapping)
        ψ_prev = nothing
        
        verbose && println("\\nTracking ", n_states_track, " states...")
        verbose && println("Initial mapping: ", initial_mapping)
        
        for (idx_amp, amp) in enumerate(amp_d_list)
            # Build driven Hamiltonian
            H_driving = build_floquet_hamiltonian(H_system, n_charge_op,
                FloquetPhyParams(omega_d=omega_d, amp_d=amp),
                FloquetSimParams(M_floquet=M_floquet), verbose=false)
            λ_driving, ψ_driving = eigenstates(H_driving)
            
            if idx_amp == 1
                # First iteration: use initial mapping
                for k in 1:n_states_track
                    eigenvals_matrix[idx_amp, k] = λ_driving[current_state_indices[k]]
                end
                ψ_prev = ψ_driving
            else
                # Track by maximum overlap
                new_state_indices = zeros(Int, n_states_track)
                
                for k in 1:n_states_track
                    prev_state = ψ_prev[current_state_indices[k]]
                    
                    # Find best overlap
                    max_overlap = 0.0
                    best_idx = current_state_indices[k]
                    
                    for j in 1:length(ψ_driving)
                        overlap = abs(dot(prev_state.data, ψ_driving[j].data))^2
                        if overlap > max_overlap
                            max_overlap = overlap
                            best_idx = j
                        end
                    end
                    
                    new_state_indices[k] = best_idx
                    eigenvals_matrix[idx_amp, k] = real.(λ_driving[best_idx])
                end
                
                current_state_indices = new_state_indices
                ψ_prev = ψ_driving
            end
            
            # Progress indicator
            if verbose && (idx_amp % 50 == 0 || idx_amp == length(amp_d_list))
                println("Progress: ", idx_amp, "/", length(amp_d_list))
            end
        end
        
        verbose && println("Tracking completed!")
        verbose && println("Final state indices: ", current_state_indices)
        
        return eigenvals_matrix, current_state_indices
    end

end