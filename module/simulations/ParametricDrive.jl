module ParametricDrive

    using QuantumToolbox
    using SpecialFunctions
    using FFTW

    include("../components/bare/Transmon.jl")
    using .Transmon: transmon_approx, Ej_eff

    export generate_wq_t, analyze_modulation_spectrum
    export run_effective_simulation, run_sine_approx_simulation, run_simulation_with_array

    # -------------------------------------------------------------------
    # Operator builders
    # -------------------------------------------------------------------

    function build_operators(Nq, Nr)
    Iq = qeye(Nq)
    Ir = qeye(Nr)
    a = tensor(Iq, destroy(Nr))
    sm = tensor(destroy(Nq), Ir)
    sp = sm'
    num_q = sp * sm
    num_r = a' * a
    return a, sm, sp, num_q, num_r
    end

    function build_projectors(Nq, Nr)
        # Assumes basis(Nq, 1) is Excited state
        P_e0 = tensor(basis(Nq, 1)*basis(Nq, 1)', basis(Nr, 0)*basis(Nr, 0)')
        P_g0 = tensor(basis(Nq, 0)*basis(Nq, 0)', basis(Nr, 0)*basis(Nr, 0)')
        P_e1 = tensor(basis(Nq, 1)*basis(Nq, 1)', basis(Nr, 1)*basis(Nr, 1)')
        P_g1 = tensor(basis(Nq, 0)*basis(Nq, 0)', basis(Nr, 1)*basis(Nr, 1)')
        return [P_e0, P_g0, P_e1, P_g1]
    end

    # Build projectors onto the dressed eigenstates of H, labeled by maximum overlap
    # with the bare states [|e,0>, |g,0>, |e,1>, |g,1>] (same order as build_projectors).
    function build_dressed_projectors(H, Nq, Nr)
        bare_states = [
            tensor(basis(Nq, 1), basis(Nr, 0)),  # |e,0>
            tensor(basis(Nq, 0), basis(Nr, 0)),  # |g,0>
            tensor(basis(Nq, 1), basis(Nr, 1)),  # |e,1>
            tensor(basis(Nq, 0), basis(Nr, 1)),  # |g,1>
        ]
        _, dressed_states = eigenstates(H)
        return map(bare_states) do b
            overlaps = [abs2(dot(b, v)) for v in dressed_states]
            v = dressed_states[argmax(overlaps)]
            v * v'
        end
    end

    # Coefficient function: f(t, p)
    function mod_coeff(p ,t)
        return p.A_m * cos(p.ω_m * t)
    end

    # Coefficient function that performs Linear Interpolation
    # This replaces 'mod_coeff'
    function array_coeff( p, t)
        # Calculate index
        idx_float = (t - p.t0) / p.dt + 1
        idx = floor(Int, idx_float)
        
        # Handle boundaries (clamp to start/end if t is slightly out of range)
        if idx < 1
            return p.data[1]
        elseif idx >= length(p.data)
            return p.data[end]
        end
        
        # Linear Interpolation: y = y1 + (y2 - y1) * fraction
        fraction = idx_float - idx
        y1 = p.data[idx]
        y2 = p.data[idx+1]
        
        return y1 + (y2 - y1) * fraction
    end

    # 1. Flux Pulse Function
    # Returns the time-dependent flux Φ(t) in units of Φ0
    # Note: Usually we need a DC offset (Parking Flux) + AC Drive

    function flux_pulse(t, A_flux, ω_flux, ϕ, DC_flux)
        return DC_flux + A_flux * cos(ω_flux * t + ϕ)
    end
    # 4. Generate Frequency vs Time
    function generate_wq_t(tlist, A_flux, ω_flux, ϕ, DC_flux, Ej_max, Ec)
        wq_t = zeros(Float64, length(tlist))
        flux_t = zeros(Float64, length(tlist))
        
        for (i, t) in enumerate(tlist)
            # Step 1: Flux
            phi_val = flux_pulse(t, A_flux, ω_flux, ϕ, DC_flux)
            flux_t[i] = phi_val
            
            # Step 2: Effective Josephson energy — Ej(t) = Ej_max * |cos(pi * Phi/Phi_0)|
            ej_val = Ej_eff(Ej_max, phi_val)
            
            # Step 3: Qubit transition frequency in Duffing approximation
            wq_t[i] = transmon_approx(ej_val, Ec)[1]
        end
        return wq_t, flux_t
    end

    # 5. Spectrum Analysis (Get Amplitude & Frequency of Main Tone)
    # Uses FFT to find the DC component and the strongest AC component
    function analyze_modulation_spectrum(tlist, wq_t)
        dt = tlist[2] - tlist[1]
        N = length(tlist)
        
        # Perform FFT
        F = rfft(wq_t)
        freqs = rfftfreq(N, 2π/dt)   # angular frequency output (rad/ns)
        
        # Amplitude Spectrum (normalized)
        # The [1] term is DC. The rest are AC.
        # Multiply by 2/N for correct single-sided amplitude scaling
        amps = abs.(F) ./ N
        amps[2:end] .*= 2 
        
        # 1. DC Component (Average Frequency)
        dc_val = amps[1] # Or simply mean(wq_t)
        
        # 2. Main Tone (Find peak excluding DC)
        # We search for the max peak starting from index 2 (ignoring DC)
        valid_range = 2:length(amps)
        max_idx = argmax(amps[valid_range]) + (valid_range[1] - 1)
        
        main_amp = amps[max_idx]
        main_freq = freqs[max_idx]
        
        return dc_val, main_amp, main_freq, freqs, amps
    end

    # --- Effective Simulation ---
    function run_effective_simulation(tlist; ω_q_avg, ω_r, g, κ, A_m, Nq=2, Nr=2, order=1,
                                        use_dressed_initial_state=false, use_dressed_e_ops=false, progress_bar=false)
        a, sm, sp, num_q, num_r = build_operators(Nq, Nr)

        Δ = ω_r - ω_q_avg
        ω_m = Δ / order
        z = A_m / ω_m
        g_eff = g * besselj(order, z)
        H_eff = g_eff * (a' * sm + a * sp)

        psi0_bare = tensor(basis(Nq, 1), basis(Nr, 0))
        if use_dressed_initial_state
            _, dressed_states = eigenstates(H_eff)
            overlaps = [abs2(dot(psi0_bare, v)) for v in dressed_states]
            psi0 = dressed_states[argmax(overlaps)]
        else
            psi0 = psi0_bare
        end
        
        c_ops = [sqrt(κ) * a]
        e_ops = use_dressed_e_ops ? build_dressed_projectors(H_eff, Nq, Nr) : build_projectors(Nq, Nr)
        
        return mesolve(H_eff, psi0, tlist, c_ops; e_ops=e_ops, abstol=1e-8, reltol=1e-6, progress_bar=progress_bar)
    end


    # Struct to hold interpolation data efficiently
    struct TimeArrayParams
        t0::Float64
        dt::Float64
        data::Vector{Float64}
    end

    function run_simulation_with_array(tlist, wq_t; ω_r, g, κ_r, γ_q, Nq=2, Nr=2,
                                        use_dressed_initial_state=false, use_dressed_e_ops=false, progress_bar=false)
        # 1. Build Operators
        a, sm, sp, num_q, num_r = build_operators(Nq, Nr)
        
        # 2. Initial State
        # Bare: |e,0> (product state of excited qubit and resonator vacuum)
        # Dressed: eigenstate of H0 = ω_r*num_r + g*(a'*sm + a*sp) with maximum
        #          overlap with the bare |e,0>
        psi0_bare = tensor(basis(Nq, 1), basis(Nr, 0))
        if use_dressed_initial_state
            H0_static = ω_r * num_r + g * (a' * sm + a * sp)
            _, dressed_states = eigenstates(H0_static)
            overlaps = [abs2(dot(psi0_bare, v)) for v in dressed_states]
            psi0 = dressed_states[argmax(overlaps)]
        else
            psi0 = psi0_bare
        end
        
        # 3. Hamiltonian Construction
        # STATIC PART: Only Resonator and Coupling
        # (Qubit frequency is now fully time-dependent, so it is removed from H0)
        H0 = ω_r * num_r + g * (a' * sm + a * sp)
        
        # DYNAMIC PART: The Qubit Number Operator
        # We will multiply this by the interpolated frequency array
        H1 = num_q
        
        # Combine: H(t) = H0 + wq_t(t) * H1
        H_t = (H0, (H1, array_coeff))
        
        # 4. Collapse & Expectation Operators
        c_ops = [sqrt(γ_q) * sm, sqrt(κ_r) * a]
        e_ops = use_dressed_e_ops ? build_dressed_projectors(H0, Nq, Nr) : build_projectors(Nq, Nr)
        
        # 5. Pack Data for Interpolation
        t0 = tlist[1]
        dt = tlist[2] - tlist[1]
        params = TimeArrayParams(t0, dt, wq_t)
        
        # 6. Solve
        return mesolve(H_t, psi0, tlist, c_ops; 
                    e_ops=e_ops, 
                    params=params, 
                    abstol=1e-8, reltol=1e-6, progress_bar=progress_bar)
    end

    function run_sine_approx_simulation(tlist; ω_q_avg, ω_r, g, κ, A_m, ω_m, Nq=2, Nr=2,
                                          use_dressed_initial_state=false, use_dressed_e_ops=false, progress_bar=false)
        a, sm, sp, num_q, num_r = build_operators(Nq, Nr)

        H0 = ω_q_avg * num_q + ω_r * num_r + g * (a' * sm + a * sp)
        H1 = num_q
        H_t = (H0, (H1, mod_coeff))

        psi0_bare = tensor(basis(Nq, 1), basis(Nr, 0))
        if use_dressed_initial_state
            _, dressed_states = eigenstates(H0)
            overlaps = [abs2(dot(psi0_bare, v)) for v in dressed_states]
            psi0 = dressed_states[argmax(overlaps)]
        else
            psi0 = psi0_bare
        end
        
        c_ops = [sqrt(κ) * a]
        e_ops = use_dressed_e_ops ? build_dressed_projectors(H0, Nq, Nr) : build_projectors(Nq, Nr)
        params = (A_m=A_m, ω_m=ω_m)
        
        return mesolve(H_t, psi0, tlist, c_ops; e_ops=e_ops, params=params, abstol=1e-8, reltol=1e-6, progress_bar=progress_bar)
    end

end # module ParametricDrive