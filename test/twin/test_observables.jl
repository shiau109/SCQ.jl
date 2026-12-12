using SCQ.Models, SCQ.Observables
using LinearAlgebra

@testset "Observables" begin
    raw = TOML.parsefile(joinpath(FIXTURES, "twin_demo", "design.toml"))
    d = parse_device(raw)
    op0 = OpPoint(; q1 = (ng = 0.0,))

    "The fixture with q2 coupled to r1 by `g`, and r1 at `f` (GHz)."
    function q2r1(; g, f = 7.10)
        r = deepcopy(raw)
        r["couplings"]["q2_r1"] = Dict("type" => "capacitive", "between" => ["q2", "r1"], "g" => g)
        r["elements"]["r1"]["f"] = f
        return parse_device(r)
    end

    @testset "exact transmon (sec. 8 reference values)" begin
        # Ec = 0.1947, Ej = 16.80 is the exact inversion of f01 = 4.912, alpha = -0.215
        spec = ModelSpec(q2 = Charge(20, 6))
        @test predict(d, :f01, :q2, OpPoint(), spec) ≈ 4.912 atol = 1e-3
        @test predict(d, :alpha, :q2, OpPoint(), spec) ≈ -0.215 atol = 1e-3
        sp = diagonalize(assemble(d, OpPoint(), spec))
        @test predict(sp, :alpha, :q2) ≈ predict(sp, :f12, :q2) - predict(sp, :f01, :q2)
        # a single element: Duffing is matched to the exact model
        for o in (:f01, :alpha)
            @test predict(d, o, :q2, OpPoint(), ModelSpec(q2 = Duffing(4))) ≈ predict(d, o, :q2, OpPoint(), spec)
        end
    end

    @testset "flux enters through the control lines" begin
        spec = ModelSpec(q1 = Charge(15, 4))
        f(op) = predict(d, :f01, :q1, op, spec)
        @test f(OpPoint(; q1_z = 0.1, q1 = (ng = 0.0,))) ≈ f(OpPoint(; q1 = (flux = 0.08, ng = 0.0)))
        @test f(OpPoint(; q1 = (flux = 0.1, ng = 0.0))) ≈ f(OpPoint(; q1 = (flux = -0.1, ng = 0.0)))
        @test f(OpPoint(; q1 = (flux = 0.1, ng = 0.0))) < f(op0)
        # the interval ng is not collapsed silently
        @test occursin("only known to lie in", errmsg(() -> f(OpPoint())))
    end

    @testset "dispersive shift = old perturbative formula" begin
        # Old TransmonResonator.dispersive_shift: the per-photon shift chi_i of
        # transmon level i, to second order in g (counter-rotating terms included).
        g, f = 0.02, 7.10
        dd = q2r1(; g, f)
        sp = diagonalize(assemble(dd, OpPoint(), ModelSpec(q2 = Charge(20, 12), r1 = Fock(6))))
        tm = local_model(dd, :q2, resolve(dd, OpPoint()), Charge(20, 12))
        chi(i) = SCQ.TransmonResonator.dispersive_shift(tm.E, tm.Q, i + 1, f, g)
        @test predict(sp, :f_r, :r1) - f ≈ chi(0) rtol = 1e-2
        full = predict(sp, :f_r, :r1; given = (q2 = 1,)) - predict(sp, :f_r, :r1)
        @test full ≈ chi(1) - chi(0) rtol = 1e-2
        # the observable chi is (f_r(0) - f_r(1)) / 2, as in scqat's readout_freq_fidelity
        @test predict(sp, :chi, [:q2, :r1]) ≈ -full / 2 rtol = 1e-9
        @test predict(sp, :chi, [:r1, :q2]) ≈ -full / 2 rtol = 1e-9
        @test predict(sp, :chi, [:q2, :r1]) > 0      # qubit below the resonator, negative alpha
        @test occursin("one transmon and one resonator", errmsg(() -> predict(sp, :chi, [:q2, :q1])))
        @test abs(full) > 1e-5                   # not a trivially small number
    end

    @testset "g01 is the vacuum Rabi splitting" begin
        g = 0.005
        f01 = predict(d, :f01, :q2, OpPoint(), ModelSpec(q2 = Charge(20, 6)))
        dd = q2r1(; g, f = f01)                  # resonator on the bare qubit transition
        sys = assemble(dd, OpPoint(), ModelSpec(q2 = Charge(20, 6), r1 = Fock(4)))
        g01 = predict(sys, :g01, [:q2, :r1])
        @test g01 ≈ g * q01(sys.locals[:q2])     # |<0|Q|1>| = 1 for a resonator
        @test predict(sys, :g01, [:r1, :q2]) == g01
        sp = diagonalize(sys)
        @test sp.E[3] - sp.E[2] ≈ 2g01 rtol = 1e-2
        # on resonance |q2=1> and |r1=1> are half and half: the label has no meaning
        @test_throws AmbiguousLabel predict(sp, :f01, :q2)
        @test occursin("avoided crossing", errmsg(() -> predict(sp, :f_r, :r1)))
        @test occursin("min_overlap must lie", errmsg(() -> predict(sp, :f01, :q2; min_overlap = 0.5)))
        # detuned by 1 GHz the same states are named without doubt
        sp_far = diagonalize(assemble(q2r1(; g, f = f01 + 1), OpPoint(), ModelSpec(q2 = Charge(20, 6), r1 = Fock(4))))
        @test dressed_index(sp_far, Dict(:q2 => 1))[2] > 0.99
        @test predict(sp_far, :f01, :q2; min_overlap = 0.99) ≈ f01 atol = 1e-3
        # the same g01 through a Duffing model (q01 is matched)
        @test predict(dd, :g01, [:q2, :r1], OpPoint(), ModelSpec(q2 = TwoLevel(), r1 = Fock(3))) ≈ g01
    end

    @testset "ZZ" begin
        # q3 at f01 = 4.17 GHz, 0.74 GHz below q2: dispersive, far from |11> <-> |20>, |02>
        r = deepcopy(raw)
        r["elements"]["q3"] = Dict("type" => "transmon", "Ec" => 0.20, "Ej" => 12.0, "ng" => 0.0)
        mk(g) = (r2 = deepcopy(r);
                 r2["couplings"]["q2_q3"] = Dict("type" => "capacitive", "between" => ["q2", "q3"], "g" => g);
                 parse_device(r2))
        spec = ModelSpec(q2 = Charge(15, 5), q3 = Charge(15, 5))
        zz(g) = predict(mk(g), :zz, [:q2, :q3], OpPoint(), spec)
        @test abs(zz(0.0)) < 1e-12
        @test zz(0.004) / zz(0.002) ≈ 4 rtol = 1e-2         # second order in g
        @test zz(0.004) == predict(mk(0.004), :zz, [:q3, :q2], OpPoint(), spec)

        # Against the textbook RWA formula, 2 g01^2 (a1 + a2) / ((D + a1)(D - a2)).
        # Counter-rotating terms (kept here) change it by about 4 % at this point.
        dd = mk(0.004)
        sp = diagonalize(assemble(dd, OpPoint(), spec))
        w1, w2 = predict(sp, :f01, :q2), predict(sp, :f01, :q3)
        a1, a2 = predict(sp, :alpha, :q2), predict(sp, :alpha, :q3)
        g01 = predict(sp, :g01, [:q2, :q3])
        D = w1 - w2
        @test predict(sp, :zz, [:q2, :q3]) ≈ 2g01^2 * (a1 + a2) / ((D + a1) * (D - a2)) rtol = 0.06
    end

    @testset "local observables" begin
        @test predict(d, :T1, :q1, op0, ModelSpec(q1 = Charge(10, 3))) ≈ 25_000
        @test occursin("elements.q2.T1", errmsg(() -> predict(d, :T1, :q2, op0, ModelSpec(q2 = Charge(10, 3)))))
        @test occursin("elements.r1.kappa_int", errmsg(() -> predict(d, :kappa, :r1, op0, ModelSpec(r1 = Fock(3)))))
        r = deepcopy(raw)
        r["elements"]["r1"]["kappa_int"] = Dict("value" => 0.1, "unit" => "MHz")
        @test predict(parse_device(r), :kappa, :r1, op0, ModelSpec(r1 = Fock(3))) ≈ 0.6e-3
    end

    @testset "what predict refuses" begin
        spec = ModelSpec(q1 = Charge(10, 4), r1 = Fock(4))
        sys = assemble(d, op0, spec)
        @test occursin("unknown observable", errmsg(() -> predict(sys, :f02, :q1)))
        @test occursin("2 targets", errmsg(() -> predict(sys, :chi, :r1)))
        @test occursin("not defined for q1", errmsg(() -> predict(sys, :f_r, :q1)))
        @test occursin("takes 2 targets", errmsg(() -> predict(sys, :zz, :q1)))
        @test occursin("also appears in `given`", errmsg(() -> predict(sys, :f01, :q1; given = (q1 = 1,))))
        @test occursin("no coupling between q2 and r1",
                       errmsg(() -> predict(d, :g01, [:q2, :r1], op0, ModelSpec(q2 = Charge(10, 3), r1 = Fock(3)))))
        @test occursin("not in the model", errmsg(() -> predict(sys, :f01, :q1; given = (c1 = 1,))))
        @test occursin("levels 0:3", errmsg(() -> predict(sys, :f01, :q1; given = (r1 = 4,))))
    end
end
