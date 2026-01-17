using QuantumToolbox
using LinearAlgebra
using SparseArrays

"""
    build_transmon_ops(Nt_cut)

Constructs the charge number operator `nt`, cosine phase operator `cos_phi`, 
and identity `It` for a transmon in the charge basis.
"""
function build_transmon_ops(Nt_cut::Int)
    dim_t = 2 * Nt_cut + 1
    charge_range = -Nt_cut:Nt_cut
    
    # Charge operator: n |n> = n |n>
    nt_mat = spdiagm(0 => charge_range)
    nt = Qobj(nt_mat)
    
    # Cosine operator: cos(phi) = 0.5 * (|n><n+1| + |n+1><n|)
    ones_off = ones(dim_t - 1)
    cos_phi_mat = 0.5 * (spdiagm(1 => ones_off) + spdiagm(-1 => ones_off)) -I
    cos_phi = Qobj(cos_phi_mat)
    
    It = qeye(dim_t)
    
    return nt, cos_phi, It
end

"""
    build_resonator_ops(Nr_cut)

Constructs the annihilation operator `a`, number operator `num_r`, 
and identity `Ir` for the resonator in the Fock basis.
"""
function build_resonator_ops(Nr_cut::Int)
    a = destroy(Nr_cut)
    num_r = a' * a
    Ir = qeye(Nr_cut)
    return a, num_r, Ir
end

"""
    transmon_hamiltonian(Ec, Ej, ng, nt, cos_phi)

Returns the bare Transmon Hamiltonian: 4Ec(n - ng)^2 - Ej*cos(phi)
Ref: Eq (2) in "Measurement-Induced Transmon Ionization"
"""
function build_transmon_hamiltonian(Ec, Ej, ng, nt, cos_phi, It)
    # H_t = 4Ec * (n - ng)^2 - Ej * cos(phi)
    return 4 * Ec * (nt - ng * It)^2 - Ej * cos_phi
end