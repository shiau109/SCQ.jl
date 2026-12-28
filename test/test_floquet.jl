@testset "Floquet" begin
    raw = TOML.parsefile(joinpath(FIXTURES, "twin_demo", "design.toml"))
    d = parse_device(raw)
    sys = assemble(d, OpPoint(), ModelSpec(q2 = Charge(15, 6)))
    H0, X, f_d = sys.H0, sys.locals[:q2].Q, 6.3
    near(a, b) = minimum(abs.(mod.(b .- a .+ f_d / 2, f_d) .- f_d / 2))

    @testset "no drive: the static levels, modulo the drive" begin
        q, m = floquet_modes(H0, X, f_d, 0.0)
        @test all(e -> near(e, q) < 1e-5, sys.locals[:q2].E)
        @test all(k -> maximum(abs2, m[:, k]) > 0.999, 1:6)
    end
    @testset "driven: the extended-space Hamiltonian agrees" begin
        q, m = floquet_modes(H0, X, f_d, 0.4)
        ref = shirley_quasienergies(H0, X, f_d, 0.4; replicas = 12)
        @test all(x -> near(x, ref) < 1e-5, q)
        @test m' * m ≈ I atol = 1e-12
    end
    @testset "ac Stark shift" begin
        # second order in the drive, from the static perturbation sum
        A = 0.05
        E, Q = sys.locals[:q2].E, X
        shift(i) = sum(abs2(A / 2 * Q[i, j]) * (1 / (E[i] - E[j] - f_d) + 1 / (E[i] - E[j] + f_d)) for j in 1:6 if j != i)
        b = floquet_basis(H0, X, f_d, [0.0, A])
        l = track(b, Matrix{ComplexF64}(I, 6, 6); reference = "bare")
        got = (b.quasi[2, l[2, 2]] - b.quasi[2, l[2, 1]]) - (b.quasi[1, l[1, 2]] - b.quasi[1, l[1, 1]])
        @test got ≈ shift(2) - shift(1) rtol = 0.02
    end
    @testset "tracking and hybridization" begin
        b = floquet_basis(H0, X, f_d, 0:0.05:0.5)
        id = Matrix{ComplexF64}(I, 6, 6)
        for ref in ("bare", "adiabatic")
            l = track(b, id; reference = ref)
            @test all(allunique, eachrow(l))
            th = hybridization(b, id, l; reference = ref)
            @test maximum(abs, th[1, :]) < 1e-3 && all(x -> -1e-4 < x < 1, th)
        end
        @test nearest_slice(b.amps, 0.13) == 4
        @test occursin("reference", errmsg(() -> track(b, id; reference = "dressed")))
        @test occursin("mode each", errmsg(() -> track(b, hcat(id, id); reference = "bare")))
    end
    @testset "one mode per state" begin
        # At 4.9 GHz two states overlap most with the same mode from 0.25 GHz on.
        b = floquet_basis(H0, X, 4.9, 0:0.05:0.5)
        w(i) = [abs2(b.modes[i, j, k]) for k in 1:6, j in 1:6]                  # state x mode
        best(i) = [argmax(w(i)[k, :]) for k in 1:6]
        @test !all(i -> allunique(best(i)), eachindex(b.amps))                  # the case is one that matters
        psi = normalize!([cis(k^2) / k for k in 1:6])
        for ref in ("bare", "adiabatic")
            l = track(b, Matrix{ComplexF64}(I, 6, 6); reference = ref)
            @test all(allunique, eachrow(l))
            @test all(i -> sum(abs2(dot(b.modes[i, l[i, k], :], psi)) for k in 1:6) ≈ 1, eachindex(b.amps))
        end
        # a state keeps the mode it overlaps by more than 1/2
        l = track(b, Matrix{ComplexF64}(I, 6, 6); reference = "bare")
        @test all(l[i, k] == best(i)[k] for i in eachindex(b.amps), k in 1:6 if maximum(w(i)[k, :]) > 0.5)
        # the largest entry first, then what is left; the largest sum would be 0.8 + 0.7
        @test SCQ.Floquet._assign([0.9 0.8; 0.7 0.1]) == [1, 2]
    end
end
