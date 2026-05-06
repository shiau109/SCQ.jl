
module Floquet

    using QuantumToolbox, SparseArrays, LinearAlgebra

    export FloquetPhyParams, FloquetSimParams
    export build_floquet_hamiltonian, floquet_propagator
    # Shirley method
    export shirley_bare_mapping, shirley_track_spectrum, shirley_track_spectrum_bare
    # Propagator method
    export propagator_bare_mapping, propagator_track_spectrum, propagator_track_spectrum_bare
    # Unified API
    export bare_state_mapping, track_spectrum
    # Deprecated aliases (for backward compatibility)
    export bare_floquet_mapping, track_eigenvalues, track_eigenvalues_bare
    export bare_propagator_mapping, track_eigenvalues_propagator

    # Define what a MISTSemiclassical needs, with sensible defaults
    Base.@kwdef struct FloquetPhyParams
        omega_d::Float64 = 0.1
        amp_d::Float64 = 0.1
    end

    # Define what a MISTSemiclassical needs, with sensible defaults
    Base.@kwdef struct FloquetSimParams
        M_floquet::Int = 5
    end


    function build_floquet_hamiltonian(H_cpb, n_charge, omega_d, amp_d, M_floquet; verbose=false)
        """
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
        """
        
        I_dim = M_floquet * 2 + 1  # Total number of Floquet replicas
        verbose && println("Number of Floquet replicas: ", I_dim)
        
        # Step 1: Create 1D array from -M_floquet to M_floquet
        floquet_indices = collect(-M_floquet:M_floquet)
        verbose && println("Floquet indices: ", floquet_indices)
        
        # Step 2: Times the 1D array by omega_d
        floquet_energies = floquet_indices * omega_d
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
        floquet_n_charge = Qobj(coupling_matrix) * amp_d/2
        n_charge_full = tensor(floquet_n_charge, n_charge)
        
        # Step 7: Sum all terms
        H_floquet = H_cpb_full + FS_full + n_charge_full
        verbose && println("H_floquet dimensions: ", size(H_floquet))
        verbose && println("H_floquet dims: ", H_floquet.dims)
        
        
        return H_floquet
    end
    build_floquet_hamiltonian(H_cpb, n_charge, phys::FloquetPhyParams, sim::FloquetSimParams; verbose=false) =
        build_floquet_hamiltonian(H_cpb, n_charge, phys.omega_d, phys.amp_d, sim.M_floquet; verbose=verbose)


    function shirley_bare_mapping(H_system, n_charge_op, omega_d, M_floquet; verbose=false)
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

    function shirley_track_spectrum(H_system, n_charge_op, omega_d, amp_d_list, M_floquet, initial_mapping; verbose=false)
        """
        Track eigenvalue evolution using Shirley (extended Floquet Hamiltonian) method.
        Adiabatic step-by-step overlap tracking.
        
        Parameters:
        - H_system: System Hamiltonian
        - n_charge_op: Charge operator in appropriate basis
        - omega_d: Drive frequency  
        - amp_d_list: Array of drive amplitudes
        - M_floquet: Number of Floquet replicas
        - initial_mapping: Initial state indices from shirley_bare_mapping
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

    function shirley_track_spectrum_bare(H_system, n_charge_op, omega_d, amp_d_list, M_floquet, initial_mapping; verbose=false)
        """
        Track eigenvalue evolution by always comparing with bare (amp=0) eigenstates.
        Uses Shirley (extended Floquet Hamiltonian) method.
        
        Unlike shirley_track_spectrum which compares each step with the previous step (adiabatic),
        this function always finds the driven eigenstate closest to the bare eigenstate.
        
        Parameters:
        - H_system: System Hamiltonian
        - n_charge_op: Charge operator in appropriate basis
        - omega_d: Drive frequency  
        - amp_d_list: Array of drive amplitudes
        - M_floquet: Number of Floquet replicas
        - initial_mapping: Initial state indices from shirley_bare_mapping
        - verbose: Print progress
        
        Returns:
        - eigenvals_matrix: Tracked eigenvalues vs drive amplitude
        - final_state_indices: Final state mapping
        """
        
        n_states_track = length(initial_mapping)
        eigenvals_matrix = zeros(length(amp_d_list), n_states_track)
        
        # Get bare eigenstates (amp=0) as the fixed reference
        H_bare = build_floquet_hamiltonian(H_system, n_charge_op,
            FloquetPhyParams(omega_d=omega_d, amp_d=0.0),
            FloquetSimParams(M_floquet=M_floquet), verbose=false)
        _, ψ_bare = eigenstates(H_bare)
        
        # Extract the bare reference states using initial_mapping
        ψ_ref = [ψ_bare[initial_mapping[k]] for k in 1:n_states_track]
        
        verbose && println("\nTracking ", n_states_track, " states (bare reference)...")
        verbose && println("Initial mapping: ", initial_mapping)
        
        final_state_indices = zeros(Int, n_states_track)
        
        for (idx_amp, amp) in enumerate(amp_d_list)
            # Build driven Hamiltonian
            H_driving = build_floquet_hamiltonian(H_system, n_charge_op,
                FloquetPhyParams(omega_d=omega_d, amp_d=amp),
                FloquetSimParams(M_floquet=M_floquet), verbose=false)
            λ_driving, ψ_driving = eigenstates(H_driving)
            
            # Always compare with bare reference states
            for k in 1:n_states_track
                max_overlap = 0.0
                best_idx = 1
                
                for j in 1:length(ψ_driving)
                    overlap = abs(dot(ψ_ref[k].data, ψ_driving[j].data))^2
                    if overlap > max_overlap
                        max_overlap = overlap
                        best_idx = j
                    end
                end
                
                eigenvals_matrix[idx_amp, k] = real.(λ_driving[best_idx])
                final_state_indices[k] = best_idx
            end
            
            # Progress indicator
            if verbose && (idx_amp % 50 == 0 || idx_amp == length(amp_d_list))
                println("Progress: ", idx_amp, "/", length(amp_d_list))
            end
        end
        
        verbose && println("Tracking completed!")
        verbose && println("Final state indices: ", final_state_indices)
        
        return eigenvals_matrix, final_state_indices
    end

    function floquet_propagator(H_system, n_charge_op, omega_d, amp_d; verbose=false)
        """
        Compute Floquet quasienergies via the propagator method.
        
        Builds a periodic Hamiltonian H(t) = H_system + amp_d * cos(omega_d * t) * n_charge_op,
        evolves the identity operator over one period to get U(T, 0),
        then diagonalizes U to extract quasienergies and Floquet modes.
        
        Parameters:
        - H_system: Static system Hamiltonian
        - n_charge_op: Charge operator (drive coupling operator)
        - omega_d: Drive frequency
        - amp_d: Drive amplitude
        - verbose: Print details
        
        Returns:
        - quasienergies: Floquet quasienergies (real, sorted)
        - floquet_modes: Eigenstates of the propagator
        - U: The one-period propagator matrix
        """
        
        T = 2π / omega_d
        
        verbose && println("Period T = ", T, " (ω_d = ", omega_d / (2π), " GHz)")
        verbose && println("System dimension: ", size(H_system, 1))
        
        # Time-dependent Hamiltonian: H_system + amp_d * cos(omega_d * t) * n_charge_op
        drive_func(p, t) = p.amp_d * cos(p.omega_d * t)
        H_periodic = QobjEvo((H_system, (n_charge_op, drive_func)))
        
        # Evolve identity operator over one period to get propagator
        params = (omega_d = omega_d, amp_d = amp_d)
        sol = sesolve(H_periodic, qeye_like(H_system), [0, T]; params=params, progress_bar=Val(false))
        U = sol.states[end]
        
        # Diagonalize propagator
        λ_U, ψ_U = eigenstates(U)
        
        # Extract quasienergies: U eigenvalue = exp(-i ε T), so ε = -angle(λ) / T
        quasienergies = -angle.(λ_U) ./ T
        
        # Sort by quasienergy
        sort_idx = sortperm(real.(quasienergies))
        quasienergies = real.(quasienergies[sort_idx])
        floquet_modes = ψ_U[sort_idx]
        
        if verbose
            println("\nQuasienergies (GHz / 2π):")
            for (i, ε) in enumerate(quasienergies)
                println("  State $i: ", round(ε / (2π), digits=6), " GHz")
            end
        end
        
        return quasienergies, floquet_modes, U
    end

    function propagator_bare_mapping(H_system, n_charge_op, omega_d; verbose=false)
        """
        Analyze Floquet mode mapping using the propagator method.
        
        Analogous to shirley_bare_mapping but uses floquet_propagator instead of
        the extended Floquet Hamiltonian. Since propagator modes live in the original
        Hilbert space, overlaps are computed directly (no m=0 replica extraction).
        
        Parameters:
        - H_system: System Hamiltonian
        - n_charge_op: Charge operator (drive coupling operator)
        - omega_d: Drive frequency
        - verbose: Print details
        
        Returns:
        - sys_to_floquet_idx: Mapping from system eigenstates to Floquet modes
        - sys_to_floquet_fidelity: Fidelity of each mapping
        - fidelity_matrix: Full fidelity matrix (n_system × n_system)
        - quasienergies: Bare (amp=0) quasienergies
        - floquet_modes: Bare (amp=0) Floquet modes
        """
        
        # Get bare propagator eigenstates (amp=0)
        quasienergies, floquet_modes, _ = floquet_propagator(H_system, n_charge_op, omega_d, 0.0; verbose=verbose)
        
        n_system_states = size(H_system, 1)
        
        # Get system eigenstates
        if isa(H_system.data, Diagonal) || isdiag(H_system.data)
            ψ_system = [basis(n_system_states, i-1) for i in 1:n_system_states]
            verbose && println("Using diagonal system - created basis states")
        else
            _, ψ_system = eigenstates(H_system)
            verbose && println("Using non-diagonal system - computed eigenstates")
        end
        
        # Build fidelity matrix: direct overlap (no replica extraction needed)
        fidelity_matrix = zeros(n_system_states, n_system_states)
        for i in 1:n_system_states
            for j in 1:n_system_states
                fidelity_matrix[i, j] = abs(dot(ψ_system[i].data, floquet_modes[j].data))^2
            end
        end
        
        # Find best mappings
        sys_to_floquet_idx = zeros(Int, n_system_states)
        sys_to_floquet_fidelity = zeros(n_system_states)
        for i in 1:n_system_states
            max_fidelity, best_j = findmax(fidelity_matrix[i, :])
            sys_to_floquet_idx[i] = best_j
            sys_to_floquet_fidelity[i] = max_fidelity
        end
        
        if verbose
            println("\n=== Propagator State Mapping Results ===")
            println("System Index | Floquet Mode | Fidelity")
            println("-------------|--------------|----------")
            for i in 1:min(10, n_system_states)
                println("     $i      |       $(sys_to_floquet_idx[i])       | $(round(sys_to_floquet_fidelity[i], digits=4))")
            end
        end
        
        return sys_to_floquet_idx, sys_to_floquet_fidelity, fidelity_matrix, quasienergies, floquet_modes
    end

    function propagator_track_spectrum(H_system, n_charge_op, omega_d, amp_d_list, initial_mapping; verbose=false)
        """
        Track eigenvalue evolution using the propagator method (adiabatic step-by-step).
        
        Same logic as shirley_track_spectrum, but uses floquet_propagator instead of
        the extended Floquet Hamiltonian to obtain eigenstates at each amplitude.
        
        Parameters:
        - H_system: System Hamiltonian
        - n_charge_op: Charge operator (drive coupling operator)
        - omega_d: Drive frequency
        - amp_d_list: Array of drive amplitudes
        - initial_mapping: Mapping from system states to propagator states (from propagator_bare_mapping)
        - verbose: Print progress
        
        Returns:
        - eigenvals_matrix: Tracked quasienergies vs drive amplitude
        - tracked_modes: List of tracked Floquet modes, tracked_modes[i][k] is the k-th tracked state at amp_d_list[i]
        - final_state_indices: Final state mapping
        """
        
        n_states_track = length(initial_mapping)
        eigenvals_matrix = zeros(length(amp_d_list), n_states_track)
        tracked_modes = Vector{Vector{Any}}()
        
        # Initialize tracking from initial_mapping
        current_state_indices = copy(initial_mapping)
        ψ_prev = nothing
        
        verbose && println("\nTracking ", n_states_track, " states (propagator method)...")
        
        for (idx_amp, amp) in enumerate(amp_d_list)
            # Get quasienergies and modes from propagator
            λ_driving, ψ_driving, _ = floquet_propagator(H_system, n_charge_op, omega_d, amp; verbose=false)
            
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
            
            # Store tracked modes in the same order as eigenvals_matrix columns
            push!(tracked_modes, [ψ_driving[current_state_indices[k]] for k in 1:n_states_track])
            
            # Progress indicator
            if verbose && (idx_amp % 50 == 0 || idx_amp == length(amp_d_list))
                println("Progress: ", idx_amp, "/", length(amp_d_list))
            end
        end
        
        verbose && println("Tracking completed!")
        verbose && println("Final state indices: ", current_state_indices)
        
        return eigenvals_matrix, tracked_modes, current_state_indices
    end

    function propagator_track_spectrum_bare(H_system, n_charge_op, omega_d, amp_d_list, initial_mapping; verbose=false)
        """
        Track eigenvalue evolution by always comparing with bare (amp=0) Floquet modes.
        Uses the propagator method.
        
        Unlike propagator_track_spectrum which compares each step with the previous step (adiabatic),
        this function always finds the driven eigenstate closest to the bare eigenstate.
        
        Parameters:
        - H_system: System Hamiltonian
        - n_charge_op: Charge operator (drive coupling operator)
        - omega_d: Drive frequency
        - amp_d_list: Array of drive amplitudes
        - initial_mapping: Mapping from system states to propagator states (from propagator_bare_mapping)
        - verbose: Print progress
        
        Returns:
        - eigenvals_matrix: Tracked quasienergies vs drive amplitude
        - tracked_modes: List of tracked Floquet modes, tracked_modes[i][k] is the k-th tracked state at amp_d_list[i]
        - final_state_indices: Final state mapping
        """
        
        n_states_track = length(initial_mapping)
        eigenvals_matrix = zeros(length(amp_d_list), n_states_track)
        tracked_modes = Vector{Vector{Any}}()
        
        # Get bare Floquet modes (amp=0) as the fixed reference
        _, ψ_bare, _ = floquet_propagator(H_system, n_charge_op, omega_d, 0.0; verbose=false)
        
        # Extract the bare reference states using initial_mapping
        ψ_ref = [ψ_bare[initial_mapping[k]] for k in 1:n_states_track]
        
        verbose && println("\nTracking ", n_states_track, " states (propagator, bare reference)...")
        verbose && println("Initial mapping: ", initial_mapping)
        
        final_state_indices = zeros(Int, n_states_track)
        
        for (idx_amp, amp) in enumerate(amp_d_list)
            # Get quasienergies and modes from propagator
            λ_driving, ψ_driving, _ = floquet_propagator(H_system, n_charge_op, omega_d, amp; verbose=false)
            
            step_indices = zeros(Int, n_states_track)
            # Always compare with bare reference states
            for k in 1:n_states_track
                max_overlap = 0.0
                best_idx = 1
                
                for j in 1:length(ψ_driving)
                    overlap = abs(dot(ψ_ref[k].data, ψ_driving[j].data))^2
                    if overlap > max_overlap
                        max_overlap = overlap
                        best_idx = j
                    end
                end
                
                eigenvals_matrix[idx_amp, k] = real.(λ_driving[best_idx])
                step_indices[k] = best_idx
                final_state_indices[k] = best_idx
            end

            push!(tracked_modes, [ψ_driving[step_indices[k]] for k in 1:n_states_track])
            
            # Progress indicator
            if verbose && (idx_amp % 50 == 0 || idx_amp == length(amp_d_list))
                println("Progress: ", idx_amp, "/", length(amp_d_list))
            end
        end
        
        verbose && println("Tracking completed!")
        verbose && println("Final state indices: ", final_state_indices)
        
        return eigenvals_matrix, tracked_modes, final_state_indices
    end

    # ================================================================
    # Unified API — dispatch on method string
    # ================================================================

    function bare_state_mapping(H_system, H_drive, omega_d; method::String, M_floquet::Union{Int,Nothing}=nothing, verbose=false)
        """
        Unified bare-state mapping that dispatches to Shirley or Propagator method.
        
        Parameters:
        - H_system: System Hamiltonian
        - H_drive: Drive coupling operator (charge operator)
        - omega_d: Drive frequency
        - method: \"Shirley\" or \"propagator\"
        - M_floquet: Number of Floquet replicas (required for Shirley, ignored for propagator)
        - verbose: Print details
        
        Returns:
        - state_mapping: Mapping from system states to Floquet/propagator states
        - mapping_fidelity: Fidelity of each mapping
        - fidelity_matrix: Full fidelity matrix
        - eigenvalues: Bare eigenvalues / quasienergies
        - eigenstates: Bare eigenstates / Floquet modes
        """
        if lowercase(method) == "shirley"
            M_floquet === nothing && error("M_floquet is required for Shirley method")
            return shirley_bare_mapping(H_system, H_drive, omega_d, M_floquet; verbose=verbose)
        elseif lowercase(method) == "propagator"
            return propagator_bare_mapping(H_system, H_drive, omega_d; verbose=verbose)
        else
            error("Unknown method: $method. Use \"Shirley\" or \"propagator\".")
        end
    end

    function track_spectrum(H_system, H_drive, omega_d, amp_d_list, initial_mapping;
                            method::String, reference::String="adiabatic",
                            M_floquet::Union{Int,Nothing}=nothing, verbose=false)
        """
        Unified spectrum tracking that dispatches to Shirley or Propagator method.
        
        Parameters:
        - H_system: System Hamiltonian
        - H_drive: Drive coupling operator (charge operator)
        - omega_d: Drive frequency
        - amp_d_list: Array of drive amplitudes
        - initial_mapping: Initial state indices from bare_state_mapping
        - method: \"Shirley\" or \"propagator\"
        - reference: \"adiabatic\" (step-by-step overlap) or \"bare\" (always compare to bare states)
        - M_floquet: Number of Floquet replicas (required for Shirley, ignored for propagator)
        - verbose: Print progress
        
        Returns:
        - eigenvals_matrix: Tracked eigenvalues/quasienergies vs drive amplitude
        - final_state_indices: Final state mapping
        """
        if lowercase(method) == "shirley"
            M_floquet === nothing && error("M_floquet is required for Shirley method")
            if lowercase(reference) == "adiabatic"
                return shirley_track_spectrum(H_system, H_drive, omega_d, amp_d_list, M_floquet, initial_mapping; verbose=verbose)
            elseif lowercase(reference) == "bare"
                return shirley_track_spectrum_bare(H_system, H_drive, omega_d, amp_d_list, M_floquet, initial_mapping; verbose=verbose)
            else
                error("Unknown reference: $reference. Use \"adiabatic\" or \"bare\".")
            end
        elseif lowercase(method) == "propagator"
            if lowercase(reference) == "adiabatic"
                eigenvals_matrix, _, final_indices = propagator_track_spectrum(H_system, H_drive, omega_d, amp_d_list, initial_mapping; verbose=verbose)
                return eigenvals_matrix, final_indices
            elseif lowercase(reference) == "bare"
                eigenvals_matrix, _, final_indices = propagator_track_spectrum_bare(H_system, H_drive, omega_d, amp_d_list, initial_mapping; verbose=verbose)
                return eigenvals_matrix, final_indices
            else
                error("Unknown reference: $reference. Use \"adiabatic\" or \"bare\".")
            end
        else
            error("Unknown method: $method. Use \"Shirley\" or \"propagator\".")
        end
    end

    # ================================================================
    # Deprecated aliases (backward compatibility)
    # ================================================================
    const bare_floquet_mapping = shirley_bare_mapping
    const track_eigenvalues = shirley_track_spectrum
    const track_eigenvalues_bare = shirley_track_spectrum_bare
    const bare_propagator_mapping = propagator_bare_mapping
    const track_eigenvalues_propagator = propagator_track_spectrum

end