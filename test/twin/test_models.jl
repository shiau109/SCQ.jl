using SCQ.Models
using LinearAlgebra
using QuantumToolbox: tensor, destroy, qeye

@testset "Models" begin
    raw = TOML.parsefile(joinpath(FIXTURES, "twin_demo", "design.toml"))
    d = parse_device(raw)
    op0 = OpPoint(; q1 = (ng = 0.0,), c1 = (ng = 0.0,))

    @testset "representations and spec" begin
        @test occursin("ncut", errmsg(() -> Charge(0, 2)))
        @test occursin("nlevels must lie in 2:5", errmsg(() -> Charge(2, 6)))
        @test_throws ArgumentError Duffing(1)
        @test_throws ArgumentError Fock(1)
        @test TwoLevel() == Duffing(2; ncut = 20)

        s = ModelSpec(r1 = Fock(10), q1 = Charge(15, 6))
        @test s == ModelSpec(:q1 => Charge(15, 6), :r1 => Fock(10))
        @test modelled(s) == [:q1, :r1]
        @test spec_string(s) == "q1=Charge(15,6); r1=Fock(10)"
        @test spec_string(ModelSpec(q1 = Duffing(4))) == "q1=Duffing(4,ncut=20)"
        @test occursin("at least one", errmsg(() -> ModelSpec()))
    end

    @testset "transmon block = old charge-basis transmon" begin
        # Same Hamiltonian as SCQ.Transmon (old code; its cos operator carries a
        # constant -1, which shifts all levels equally).
        Ec, Ej, ngv, ncut, k = 0.21, 14.3, 0.3, 15, 6
        dd = parse_device(Dict("elements" => Dict("t" => Dict(
            "type" => "transmon", "Ec" => Ec, "Ej" => Ej, "ng" => ngv))))
        pp = resolve(dd, OpPoint())
        m = local_model(dd, :t, pp, Charge(ncut, k))

        H_old, n_old, _ = SCQ.Transmon.build_transmon_hamiltonian(Ec, Ej, ngv, ncut)
        ev_old = eigvals(Hermitian(Matrix(H_old.data)))
        @test m.E ≈ (ev_old[1:k] .- ev_old[1]) atol = 1e-9

        _, n_e, _ = SCQ.Transmon.build_transmon_hamiltonian(Ec, Ej, ngv, ncut, k)
        offdiag(A) = [abs(A[i, j]) for i in 1:k, j in 1:k if i != j]
        @test offdiag(m.Q) ≈ offdiag(Matrix(n_e.data)) atol = 1e-9
        @test q01(m) ≈ abs(Matrix(n_e.data)[1, 2])
        @test real(m.lower[1, 2]) ≈ 1.0
        @test m.Q ≈ m.Q'

        # Duffing is matched to the same exact model: f01, alpha and q01 agree
        md = local_model(dd, :t, pp, Duffing(5; ncut))
        @test md.E[2] ≈ m.E[2]
        @test md.E[3] - 2md.E[2] ≈ m.E[3] - 2m.E[2]
        @test q01(md) ≈ q01(m)
        @test md.lower ≈ diagm(1 => sqrt.(1.0:4))
    end

    @testset "tunable Ej = old Ej_eff" begin
        pp = resolve(d, OpPoint(; q1 = (flux = 0.13, ng = 0.0)))
        m = local_model(d, :q1, pp, Charge(15, 4))
        @test m.params[:Ej] ≈ SCQ.Transmon.Ej_eff(18.0, 0.13, 0.3)
        @test m.params[:flux] == 0.13
        @test occursin("cannot be modelled as Fock",
                       errmsg(() -> local_model(d, :q1, pp, Fock(4))))
    end

    @testset "2pi enters H0 once" begin
        sys = assemble(d, OpPoint(), ModelSpec(r1 = Fock(5)))
        @test sys.H0 ≈ 2pi .* diagm(7.10 .* (0:4))
        @test sys.dims == [5] && isempty(sys.couplings)
    end

    @testset "couplings follow the spec" begin
        @test assemble(d, op0, ModelSpec(q1 = Charge(10, 4), c1 = Charge(10, 4))).couplings == [:q1_c1]
        @test isempty(assemble(d, op0, ModelSpec(q1 = Charge(10, 4), q2 = Charge(10, 4))).couplings)
        @test assemble(d, op0, ModelSpec(q1 = Charge(10, 4), r1 = Fock(4), c1 = Charge(10, 3))).couplings ==
              [:q1_c1, :q1_r1]
    end

    @testset "transmon + resonator = old qr_coupling Hamiltonian" begin
        # Old studies/qr_coupling: H = f a'a + H_t - i g (n - ng)(a - a'),
        # here in cyclic GHz; the new H0 is the same times 2pi.
        ncut, k, nr = 15, 6, 8
        flux, ngv = 0.07, 0.2
        sys = assemble(d, OpPoint(; q1 = (flux = flux, ng = ngv)), ModelSpec(q1 = Charge(ncut, k), r1 = Fock(nr)))
        Ej = SCQ.Transmon.Ej_eff(18.0, flux, 0.3)
        H_t, n_t, _ = SCQ.Transmon.build_transmon_hamiltonian(0.20, Ej, ngv, ncut, k)
        a = destroy(nr)
        H_old = 7.10 * tensor(qeye(k), a' * a) + tensor(H_t, qeye(nr)) -
                1im * 0.090 * tensor(n_t - ngv * qeye(k), a - a')
        ev_old = eigvals(Hermitian(Matrix(H_old.data)))
        ev_new = eigvals(Hermitian(sys.H0)) ./ 2pi
        @test ev_new .- ev_new[1] ≈ ev_old .- ev_old[1] atol = 1e-9
    end

    @testset "bare_index follows the tensor order" begin
        sys = assemble(d, op0, ModelSpec(q1 = Charge(10, 6), r1 = Fock(8)))
        @test sys.elements == [:q1, :r1] && sys.dims == [6, 8]
        @test bare_index(sys, Dict{Symbol,Int}()) == 1
        @test bare_index(sys, Dict(:r1 => 1)) == 2
        @test bare_index(sys, Dict(:q1 => 1)) == 9
        @test bare_index(sys, Dict(:q1 => 2, :r1 => 3)) == 1 + 2 * 8 + 3
        @test occursin("outside its model", errmsg(() -> bare_index(sys, Dict(:r1 => 8))))
        @test occursin("not in the model", errmsg(() -> bare_index(sys, Dict(:q2 => 1))))
        # embed is consistent with bare_index
        N_r = embed(sys, :r1, diagm(ComplexF64.(0:7)))
        @test real(N_r[bare_index(sys, Dict(:q1 => 2, :r1 => 3)), bare_index(sys, Dict(:q1 => 2, :r1 => 3))]) == 3
    end

    @testset "what assemble refuses" begin
        r2 = deepcopy(raw)
        delete!(r2["elements"]["q2"], "Ej")
        delete!(r2["elements"]["r1"], "f")
        d2 = parse_device(r2)
        msg = errmsg(() -> assemble(d2, op0, ModelSpec(q2 = Charge(10, 4), r1 = Fock(4))))
        @test occursin("elements.q2.Ej", msg) && occursin("elements.r1.f", msg)

        @test occursin("not an element of the device", errmsg(() -> assemble(d, op0, ModelSpec(qx = Fock(3)))))
        # ng of q1 is an interval: not collapsed silently
        @test occursin("only known to lie in", errmsg(() -> assemble(d, OpPoint(), ModelSpec(q1 = Charge(10, 4)))))
        @test occursin("only known to lie in", errmsg(() -> assemble(d, OpPoint(), ModelSpec(q1 = Duffing(3)))))
    end

    @testset "dissipation" begin
        @test isempty(assemble(d, op0, ModelSpec(q2 = Charge(10, 3))).c_ops)
        msg = errmsg(() -> assemble(d, op0, ModelSpec(q1 = Charge(10, 3), r1 = Fock(3)); dissipation = true))
        @test occursin("elements.q1.Tphi", msg) && occursin("elements.r1.kappa_int", msg)

        r3 = deepcopy(raw)
        r3["elements"]["q2"]["T1"] = Dict("value" => 30, "unit" => "us")
        r3["elements"]["q2"]["Tphi"] = Dict("value" => 40, "unit" => "us")
        r3["elements"]["r1"]["kappa_int"] = Dict("value" => 0.1, "unit" => "MHz")
        d3 = parse_device(r3)
        sys = assemble(d3, op0, ModelSpec(q2 = Duffing(3), r1 = Fock(4)); dissipation = true)
        @test sys.c_labels == ["q2:T1", "q2:Tphi", "r1:kappa"]
        @test sys.c_ops[3] ≈ sqrt(2pi * 0.6e-3) .* embed(sys, :r1, diagm(1 => sqrt.(1.0:3)))
        @test sys.c_ops[1] ≈ sqrt(1 / 30_000) .* embed(sys, :q2, diagm(1 => sqrt.(1.0:2)))
        @test sys.c_ops[2] ≈ sqrt(2 / 40_000) .* embed(sys, :q2, diagm(ComplexF64.(0:2)))
    end
end
