module DuffingOscillator
    using QuantumToolbox, LinearAlgebra, SparseArrays

    export build_duffing_hamiltonian

    #PHYSICAL REVIEW APPLIED 16, 054039 (2021)
    """
        build_duffing_ops(n_levels)

    Constructs the annihilation operator `a`, number operator `num`, 
    and identity `Id` for a transmon in the Duffing (Fock) basis.

    Args:
        n_levels: The number of energy levels to keep (truncation dimension).
                Unlike 'Nt_cut' in charge basis, this is the total dimension.
                (e.g., n_levels=3 keeps |0>, |1>, |2>)
    """
    function build_duffing_ops(n_levels::Int)
        # Annihilation operator a
        a = destroy(n_levels)
        
        # Number operator n = a^dagger * a
        num = a'* a
        
        return a, num
    end

    """
        build_duffing_hamiltonian(ω_q, α, a, adag)

    Returns the Duffing Oscillator Hamiltonian: omega * a'a - α/2 * a'a'aa
    """
    function build_duffing_hamiltonian(ω_q, α, n_levels)

        a, num = build_duffing_ops(n_levels)
        # H = w * n - (α/2) * a^dagger * n * a
        # Note: a^dagger * a^dagger * a * a is equivalent to n * (n - 1)
        
        # Term 1: Harmonic part
        H_harmonic = ω_q * (a' * a)
        
        # Term 2: Anharmonic part (Kerr nonlinearity)
        # We use a^dagger * a^dagger * a * a
        H_anharmonic = +0.5 * α * ( a' * a' * a * a )
        H = H_harmonic + H_anharmonic
        return H, a
    end
end
