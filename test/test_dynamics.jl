@testset "Dynamics" begin
    raw = TOML.parsefile(joinpath(FIXTURES, "twin_demo", "design.toml"))
    # two equal tunable qubits with a known exchange rate, and a resonator
    tunable(ej) = Dict{String,Any}("type" => "tunable_transmon", "Ec" => 0.2, "Ej_max" => ej, "d" => 0.1,
                                   "flux_offset" => 0.0, "ng" => 0.0, "T1" => 2000.0, "Tphi" => 1e9)
    dev(; g = 0.01, T1 = 2000.0) = parse_device(Dict(
        "elements" => Dict("a" => merge(tunable(16.0), Dict("T1" => T1)), "b" => merge(tunable(20.0), Dict("T1" => T1)),
                           "r" => Dict("type" => "resonator", "f" => 7.0, "kappa_int" => 0.0, "kappa_ext" => 1e-4)),
        "couplings" => Dict("ab" => Dict("type" => "capacitive", "between" => ["a", "b"], "g" => g),
                            "ar" => Dict("type" => "capacitive", "between" => ["a", "r"], "g" => 0.05))))
    d, op = dev(), OpPoint()
    two = ModelSpec(a = TwoLevel(), b = TwoLevel())

    @testset "flux_for inverts f01" begin
        phi = flux_for(d, op, :b, 5.0)
        @test 0 < phi < 0.5
        @test predict(d, :f01, :b, OpPoint(; b = (flux = phi,)), ModelSpec(b = Charge(20, 3))) ≈ 5.0 atol = 1e-9
        # the solution nearest to the present flux
        @test flux_for(d, OpPoint(; b = (flux = -0.1,)), :b, 5.0) ≈ -phi
        @test flux_for(d, OpPoint(; b = (flux = 1.05,)), :b, 5.0) ≈ 1 + phi
        @test occursin("cannot reach", errmsg(() -> flux_for(d, op, :b, 9.0)))
        @test occursin("cannot be tuned", errmsg(() -> flux_for(d, op, :r, 5.0)))
    end

    @testset "H(t) is assemble at the flux of that instant" begin
        for spec in (ModelSpec(a = Charge(15, 4), b = Charge(15, 3), r = Fock(3)),
                     ModelSpec(a = Duffing(4), b = Duffing(3)), two)
            s = modulate!(Schedule(), :a, t -> 0.1 * sin(0.3t))
            step!(s, :b, 10.0, 20.0, 0.21)
            m = time_model(d, op, spec, s, 0:0.1:40)
            for t in (0.0, 3.3, 12.0, 37.0)
                at = OpPoint(; a = (flux = 0.1 * sin(0.3t),), b = (flux = 10 <= t < 20 ? 0.21 : 0.0,))
                @test Matrix(m.H(t).data) ≈ assemble(d, at, spec).H0 atol = 1e-5
            end
            @test m.stops == [10.0, 20.0]
        end
    end

    @testset "resonant swap at the rate g01" begin
        phi = flux_for(d, op, :b, predict(d, :f01, :a, op, ModelSpec(a = Charge(20, 3))))
        at = OpPoint(; b = (flux = phi,))
        g01 = predict(d, :g01, [:a, :b], at, two)
        ts = 0:0.5:100
        s = step!(Schedule(), :b, 0.0, 100.5, phi)                  # moved there by the schedule
        m = time_model(d, op, two, s, ts)
        r = evolve(m, Dict(:a => 1), ts; observables = number_operators(m.sys))
        @test r.expect[1, :] ≈ cos.(2pi * g01 .* ts) .^ 2 atol = 0.01
        @test r.expect[1, :] .+ r.expect[2, :] ≈ ones(length(ts)) atol = 0.01
    end

    @testset "a gated coupling acts only in its window" begin
        s = gate!(Schedule(), :ab, 30.0, 45.0)
        eq = OpPoint(; b = (flux = flux_for(d, op, :b, predict(d, :f01, :a, op, ModelSpec(a = Charge(20, 3)))),))
        ts = 0:1.0:100
        m = time_model(d, eq, two, s, ts)
        P = evolve(m, Dict(:a => 1), ts; observables = number_operators(m.sys)).expect[1, :]
        @test all(≈(1; atol = 1e-6), P[1:30]) && P[46] < 0.5
        @test all(≈(P[46]; atol = 1e-5), P[46:end])
    end

    @testset "relaxation, saved states, dressed start" begin
        ts = 0:10.0:1000
        one = ModelSpec(a = TwoLevel())
        m = time_model(d, op, one, Schedule(), ts; dissipation = true)
        r = evolve(m, Dict(:a => 1), ts; observables = number_operators(m.sys), save_at = [500.0])
        @test r.expect[1, :] ≈ exp.(-ts ./ 2000) atol = 1e-6
        @test real(only(r.states)[2, 2]) ≈ exp(-500 / 2000) atol = 1e-6
        # a dressed eigenstate does not move
        spec = ModelSpec(a = Duffing(3), r = Fock(4))
        m = time_model(d, op, spec, Schedule(), 0:1.0:50)
        ops, labels = level_projectors(m.sys)
        @test labels[1:2] == ["00", "01"] && length(ops) == 12
        P = evolve(m, Dict(:a => 1), 0:1.0:50; observables = ops, dressed = true).expect
        @test P[labels .== "10", 1] ≈ P[labels .== "10", end] atol = 1e-6
        @test sum(P; dims = 1) ≈ ones(1, 51) atol = 1e-5
    end

    @testset "what a schedule refuses" begin
        tm(s) = errmsg(() -> time_model(d, op, two, s, 0:1.0:10))
        @test occursin("not in the model", tm(step!(Schedule(), :r, 0, 1, 0.1)))
        @test occursin("not a coupling", tm(gate!(Schedule(), :ar, 0, 1)))
        @test occursin("overlap", errmsg(() -> step!(step!(Schedule(), :a, 0, 5, 0.1), :a, 4, 6, 0.1)))
        @test occursin("t_on < t_off", errmsg(() -> gate!(Schedule(), :ab, 5, 5)))
    end

    @testset "anchor: the device moved to today's f01" begin
        d = device(open_twin(joinpath(@__DIR__, "..", "devices", "pair_with_coupler")))
        spec = ModelSpec(q1 = Charge(10, 4), q2 = Charge(10, 3), c = Charge(10, 3))
        op = OpPoint(q2_z = 0.05, c_z = 0.26)
        now = Dict(:q1 => 5.19, :q2 => 4.61)
        a, ch = anchor(d, op, spec, now; by = Dict(:q2 => :flux_offset))
        # dressed, both at once, and through the parameter asked for
        @test predict(a, :f01, :q1, op, spec) ≈ 5.19 atol = 1e-8
        @test predict(a, :f01, :q2, op, spec) ≈ 4.61 atol = 1e-8
        @test nominal(a, :q2, :Ej_max) == nominal(d, :q2, :Ej_max) && nominal(a, :q1, :flux_offset) == 0
        @test [(x.element, x.parameter) for x in ch] == [(:q1, :Ej_max), (:q2, :flux_offset)]
        @test ch[1].missed ≈ 5.19 - predict(d, :f01, :q1, op, spec) atol = 1e-12
        @test 0 < nominal(a, :q2, :flux_offset) < 0.2                    # the nearer of the two solutions
        # the device it came from is untouched, and what is already right stays
        same, ch = anchor(a, op, spec, now)
        @test all(x -> x.from == x.to, ch)
        @test occursin("cannot reach", errmsg(() -> anchor(d, op, spec, Dict(:q2 => 5.5); by = Dict(:q2 => :flux_offset))))
        @test occursin("not in the model", errmsg(() -> anchor(d, op, ModelSpec(q1 = Charge(10, 3)), Dict(:q2 => 4.6))))
        @test occursin("has no f01", errmsg(() -> anchor(d, op, spec, Dict(:q1 => 5.2); by = Dict(:q2 => :Ej))))
    end
end
