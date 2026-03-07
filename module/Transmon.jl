module Transmon
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export TransmonPhyParams, TransmonSimParams
    export build_transmon_hamiltonian, build_transmon_ops
    export transmon_approx, Ej_eff, get_diagonal_elements

    # Define the physical reality of the Transmon
    Base.@kwdef struct TransmonPhyParams
        Ec::Float64 = 0.202   # Charging energy (GHz)
        Ej::Float64 = 6.721   # Josephson energy (GHz)
        ng::Float64 = 0.0     # Effective gate charge (dimensionless)
    end

    # Define the numerical matrix constraints
    Base.@kwdef struct TransmonSimParams
        n_charge_cut::Int = 20                   # Defines charge basis size: (-N to N)
        n_energy_cut::Union{Int, Nothing} = 10   # Set to 'nothing' to skip energy truncation
    end

    """
        build_transmon_ops(n_charge_cut)

    Constructs the charge number operator `n_charge` and cosine phase operator `cos_phi` for a transmon in the charge basis.
    """
    function build_transmon_ops(n_charge_cut::Int)
        dim_t = 2 * n_charge_cut + 1
        charge_range = -n_charge_cut:n_charge_cut
        
        # Charge operator: n |n> = n |n>
        n_charge_mat = spdiagm(0 => charge_range)
        n_charge = Qobj(n_charge_mat)
        
        # Cosine operator: cos(phi) = 0.5 * (|n><n+1| + |n+1><n|)
        ones_off = ones(dim_t - 1)
        cos_phi_mat = 0.5 * (spdiagm(1 => ones_off) + spdiagm(-1 => ones_off)) -I
        cos_phi = Qobj(cos_phi_mat)
        
        
        
        return n_charge, cos_phi
    end

    """
        build_transmon_hamiltonian(Ec, Ej, ng, n_charge_cut [, n_energy_cut])
        build_transmon_hamiltonian(phys::TransmonPhyParams, sim::TransmonSimParams)

    Returns the bare Transmon Hamiltonian: 4Ec(n - ng)^2 - Ej*cos(phi)
    If `n_energy_cut` is provided (or `sim.n_energy_cut !== nothing`), returns the
    Hamiltonian truncated to the energy eigenbasis; otherwise returns the charge basis.
    """
    function build_transmon_hamiltonian(Ec, Ej, ng, n_charge_cut, n_energy_cut=nothing)
        if n_energy_cut === nothing
            H, n_charge, cos_phi = transmon_charge_basis(Ec, Ej, ng, n_charge_cut)
        else 
            H, n_charge, cos_phi = transmon_energy_basis(Ec, Ej, ng, n_charge_cut, n_energy_cut)
        end
        return H, n_charge, cos_phi
    end
    build_transmon_hamiltonian(p::TransmonPhyParams, s::TransmonSimParams) =
        build_transmon_hamiltonian(p.Ec, p.Ej, p.ng, s.n_charge_cut, s.n_energy_cut)

    function transmon_charge_basis(Ec, Ej, ng, n_charge_cut)

        n_charge, cos_phi = build_transmon_ops(n_charge_cut)
        
        # Ensure n_charge is square and get its dimension
        @assert size(n_charge, 1) == size(n_charge, 2) "n_charge must be a square matrix"
        It = qeye(size(n_charge, 1))
        H = 4 * Ec * (n_charge - ng * It)^2 - Ej * cos_phi
        return H, n_charge, cos_phi
    end


    function transmon_energy_basis( Ec, Ej, ng, n_charge_cut, n_energy_cut )
        # Reuse your existing function
        H_charge, n_charge_op, cos_phi_op = transmon_charge_basis(Ec, Ej, ng, n_charge_cut)
        λ_chargebasis, ψ_chargebasis, U_chargebasis = eigenstates(H_charge)
        
        # Truncate
        H_energybasis = Qobj(diagm(λ_chargebasis[1:n_energy_cut]))
        U_trunc = U_chargebasis[:, 1:n_energy_cut]
        
        # Transform operators to energy basis
        # n_charge_new = U' * n * U
        n_charge_energybasis = Qobj(U_trunc' * n_charge_op.data * U_trunc)
        cos_phi_energybasis = Qobj(U_trunc' * cos_phi_op.data * U_trunc)
        
        return H_energybasis, n_charge_energybasis, cos_phi_energybasis
    end

    """
        transmon_approx(Ej, Ec)
        transmon_approx(phys::TransmonPhyParams)

    Helper to convert bare circuit parameters Ec and Ej to Duffing parameters.
    Approximation valid for transmon regime (Ej >> Ec).
    """
    function transmon_approx(Ej, Ec)
        ω_q = sqrt(8 * Ej * Ec) - Ec
        α = -Ec
        return ω_q, α
    end
    transmon_approx(p::TransmonPhyParams) = transmon_approx(p.Ej, p.Ec)

    function Ej_eff(Ej_max, flux_ratio, d=0)
        return Ej_max * sqrt( cos( π * flux_ratio)^2 + d^2 * sin( π * flux_ratio)^2 )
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

end # module Transmon