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