using SCQ.Models, SCQ.Observables, SCQ.Inference
using LinearAlgebra

@testset "Inference" begin
    raw = TOML.parsefile(joinpath(FIXTURES, "twin_demo", "design.toml"))
    d = parse_device(raw)
    rec(obs, t, v, s; at = OpPoint(), cd = "CD1") =
        Record(obs, Symbol.(vcat(t)), at, v, s, cd, Dict{String,Any}())
    "A device from the fixture with some parameters set exactly."
    truth(dev, vals...) = with_params(dev, Dict(k => Param(Fixed(v), kind) for (k, v, kind) in vals))
    "Noise-free (or given-noise) records of `dev`."
    measure(dev, obs, t, at, spec, s; noise = 0.0, cd = "CD1") =
        rec(obs, t, predict(dev, obs, t, at, spec) + noise * s, s; at, cd)

    @testset "spec round trip" begin
        s = ModelSpec(q1 = Charge(15, 6), q2 = Duffing(4; ncut = 18), r1 = Fock(10))
        @test parse_spec(spec_string(s)) == s
        @test parse_spec(Dict("q1" => "TwoLevel()")) == ModelSpec(q1 = TwoLevel())
        @test occursin("unknown representation", errmsg(() -> parse_spec("q1=Foo(3)")))
        @test occursin("not a representation", errmsg(() -> parse_spec("q1=Charge")))
    end

    @testset "exact inversion of f01 and alpha (sec. 8)" begin
        # q2's Ec and Ej are Fixed in the design: freed, they have no prior
        recs = [rec(:f01, :q2, 4.912, 1e-4), rec(:alpha, :q2, -0.215, 1e-4)]
        cal = calibrate(d, d, recs; free = ["q2.Ec", "q2.Ej"], spec = ModelSpec(q2 = Charge(20, 4)),
                        start = Dict("q2.Ec" => 0.215, "q2.Ej" => 15.28))     # the naive values
        Ej_old, Ec_old = Reference.fit_transmon_params(4.912, -0.215, 0.0)
        # the records are reproduced exactly; the old Nelder-Mead fit stops 49 kHz short in alpha
        @test all(r -> abs(r.predicted - r.record.value) < 1e-9, cal.residuals)
        @test estimate(cal, "q2.Ec").value ≈ Ec_old rtol = 1e-3
        @test estimate(cal, "q2.Ej").value ≈ Ej_old rtol = 1e-3
        @test estimate(cal, "q2.Ec").value ≈ 0.1947 atol = 1e-4
        @test cal.dof == 0 && isnan(cal.chi2_red)
        # the covariance is the inverse of the analytic 2x2 information
        J(i) = (h = 1e-5; f(x) = [predict(truth(d, ((:q2, :Ec), x[1], :freq), ((:q2, :Ej), x[2], :freq)), o, :q2,
                                  OpPoint(), ModelSpec(q2 = Charge(20, 4))) for o in (:f01, :alpha)];
                x = [e.value for e in cal.estimates]; e = [i == 1, i == 2] .* h; (f(x + e) - f(x - e)) / 2h)
        Jm = hcat(J(1), J(2)) ./ 1e-4
        @test cal.covariance ≈ inv(Jm' * Jm) rtol = 1e-3
    end

    @testset "one linear parameter = precision-weighted mean" begin
        r = deepcopy(raw)
        r["elements"]["q2"]["T1"] = Dict("value" => 30, "sigma" => 10, "unit" => "us")
        dd = parse_device(r)
        recs = [rec(:T1, :q2, 22_000.0, 2000.0), rec(:T1, :q2, 26_000.0, 4000.0)]
        cal = calibrate(dd, dd, recs; free = ["q2.T1"], spec = ModelSpec(q2 = Charge(10, 3)))
        w = 1 ./ [10_000.0, 2000.0, 4000.0] .^ 2
        e = estimate(cal, "q2.T1")
        @test e.value ≈ sum(w .* [30_000, 22_000, 26_000]) / sum(w) rtol = 1e-6
        @test e.sigma ≈ 1 / sqrt(sum(w)) rtol = 1e-4
        @test cal.dof == 2
    end

    spec1 = ModelSpec(q1 = Charge(15, 4))
    free1 = ["q1.Ec", "q1.Ej_max", "q1.d", "q1.flux_offset", "q1_z.M.q1"]
    true1 = truth(d, ((:q1, :Ec), 0.208, :freq), ((:q1, :Ej_max), 16.9, :freq), ((:q1, :d), 0.38, :none),
                  ((:q1, :flux_offset), 0.12, :flux), ((:q1_z, :M, :q1), 0.71, :flux_per_voltage))
    at(V) = OpPoint(; q1_z = V, q1 = (ng = 0.0,))

    @testset "f01(V) and alpha together" begin
        noise = [0.3, -1.1, 0.7, 0.2, -0.6, 1.4, -0.9, 0.1, 0.8, -0.4, 0.5]
        recs = [measure(true1, :f01, :q1, at(V), spec1, 2e-4; noise = n)
                for (V, n) in zip(range(-0.6, 0.6; length = 11), noise)]
        push!(recs, measure(true1, :alpha, :q1, at(0.0), spec1, 5e-4; noise = -0.5))
        cal = calibrate(d, d, recs; free = free1, spec = spec1)
        for (name, v) in ("q1.Ec" => 0.208, "q1.Ej_max" => 16.9, "q1.d" => 0.38,
                          "q1.flux_offset" => 0.12, "q1_z.M.q1" => 0.71)
            e = estimate(cal, name)
            @test abs(e.value - v) < 4e.sigma
            @test e.sigma < 0.2 * spread(e.prior)
        end
        @test cal.dof == 12 && 0.1 < cal.chi2_red < 3
        @test isempty(cal.undetermined) && all(x -> x.strength > 1, cal.directions)
        @test cal.agreeing >= 1
        # the input devices are untouched, the result holds the estimates
        @test nominal(d, :q1, :Ec) == 0.20
        @test param(cal.device, :q1, :Ec).belief == Gaussian(estimate(cal, "q1.Ec").value, estimate(cal, "q1.Ec").sigma)
        @test occursin("identifiability", sprint(show, MIME("text/plain"), cal))
    end

    @testset "what the records cannot determine" begin
        # one f01 cannot give both Ec and Ej
        one_ = [measure(d, :f01, :q2, OpPoint(), ModelSpec(q2 = Charge(15, 4)), 1e-4)]
        cal = calibrate(d, d, one_; free = ["q2.Ec", "q2.Ej"], spec = ModelSpec(q2 = Charge(15, 4)))
        @test sort(cal.undetermined) == ["q2.Ec", "q2.Ej"]
        @test cal.directions[end].strength < 1e-3
        @test occursin("undetermined", sprint(show, MIME("text/plain"), cal))

        # with priors the same question has a finite answer, and the report says who supplied it
        one_ = [measure(true1, :f01, :q1, at(0.0), spec1, 1e-4)]
        cal = calibrate(d, d, one_; free = ["q1.Ec", "q1.Ej_max"], spec = spec1)
        @test isempty(cal.undetermined)
        @test cal.directions[1].strength > 1 && cal.directions[2].strength < 1
        @test abs(cal.covariance[1, 2]) / sqrt(cal.covariance[1, 1] * cal.covariance[2, 2]) > 0.99
    end

    @testset "a second solution is reported" begin
        # with symmetric records, the sign of the flux offset is free
        r = deepcopy(raw)
        r["elements"]["q1"]["flux_offset"] = Dict("value" => 0.0, "sigma" => 0.2)
        dd = parse_device(r)
        t = truth(dd, ((:q1, :flux_offset), 0.15, :flux))
        cal = calibrate(dd, dd, [measure(t, :f01, :q1, at(0.0), spec1, 1e-3)]; free = ["q1.flux_offset"], spec = spec1)
        @test length(cal.alternatives) == 1
        @test cal.alternatives[1].values[1] ≈ -estimate(cal, "q1.flux_offset").value rtol = 1e-3
        @test occursin("ANOTHER SOLUTION", sprint(show, MIME("text/plain"), cal))
    end

    @testset "nuisance ng" begin
        # Ej/Ec = 15: f01 depends visibly on ng
        dd = parse_device(Dict("elements" => Dict("t" => Dict("type" => "transmon",
            "Ec" => Dict("value" => 0.30, "sigma" => 0.05), "Ej" => Dict("value" => 4.5, "sigma" => 1.0),
            "ng" => Dict("range" => [0.0, 0.5])))))
        s = ModelSpec(t = Charge(12, 4))
        fix(x) = OpPoint(; t = (ng = x,))
        recs = [rec(:f01, :t, predict(dd, :f01, :t, fix(0.2), s), 1e-4),
                rec(:alpha, :t, predict(dd, :alpha, :t, fix(0.2), s), 1e-4)]
        go(; kw...) = calibrate(dd, dd, recs; free = ["t.Ec", "t.Ej"], spec = s, kw...)
        @test occursin("only known to lie in", errmsg(go))

        prof = go(; nuisance = Dict("t.ng" => Profile(5)))
        @test length(prof.profile) == 5
        # no (Ec, Ej) reproduces both records at ng >= 0.375: those values carry no weight,
        # the three others fit equally well and count about equally
        ws = [p.weight for p in prof.profile]
        @test sum(ws) ≈ 1 && all(0.3 .< ws[1:3] .< 0.37) && all(ws[4:5] .== 0)
        ecs = [p.values[1] for p in prof.profile[1:3]]
        e = estimate(prof, "t.Ec")
        @test minimum(ecs) < 0.30 < maximum(ecs)
        @test e.value ≈ sum(ws[1:3] .* ecs)
        @test prof.chi2_data < 1
        at02 = calibrate(dd, dd, [rec(r.observable, :t, r.value, r.sigma; at = fix(0.2)) for r in recs];
                         free = ["t.Ec", "t.Ej"], spec = s)
        @test estimate(at02, "t.Ec").value ≈ 0.30 rtol = 1e-4
        @test e.sigma > 5 * estimate(at02, "t.Ec").sigma       # not knowing ng costs precision
        @test param(prof.device, :t, :ng).belief == Interval(0.0, 0.5)

        marg = go(; nuisance = Dict("t.ng" => Marginalize(8)))
        fitted = [x.predicted for x in marg.residuals]
        mean_f01 = sum(predict(marg.device, :f01, :t, fix(0.5 * (i - 0.5) / 8), s) for i in 1:8) / 8
        @test fitted[1] ≈ mean_f01
        @test isempty(marg.profile)
    end

    @testset "cooldowns" begin
        # Ec, Ej_max shared; the offset moves between cooldowns
        Vs = (-0.3, 0.0, 0.3)
        dev2(off) = with_params(true1, Dict((:q1, :flux_offset) => Param(Fixed(off), :flux)))
        recs = [measure(dev2(off), :f01, :q1, at(V), spec1, 2e-4; cd)
                for (cd, off) in ("CD1" => 0.12, "CD2" => -0.05) for V in Vs]
        fr = ["q1.Ej_max", "q1.flux_offset"]
        base = with_params(true1, Dict((:q1, :Ej_max) => Param(Gaussian(17.5, 1.0), :freq),
                                       (:q1, :flux_offset) => Param(Gaussian(0.0, 0.3), :flux; scope = :cooldown)))
        @test occursin("span cooldowns", errmsg(() -> calibrate(base, base, recs; free = fr, spec = spec1)))
        cal = calibrate(base, base, recs; free = fr, spec = spec1, cooldown = "CD2")
        @test [e.name for e in cal.estimates] == ["q1.Ej_max", "q1.flux_offset@CD1", "q1.flux_offset@CD2"]
        @test estimate(cal, "q1.Ej_max").value ≈ 16.9 rtol = 1e-4
        @test estimate(cal, "q1.flux_offset@CD1").value ≈ 0.12 atol = 1e-3
        @test nominal(cal.device, :q1, :flux_offset) ≈ -0.05 atol = 1e-3
    end

    @testset "an unnameable start is skipped, a hopeless one is explained" begin
        f01 = predict(d, :f01, :q2, OpPoint(), ModelSpec(q2 = Charge(15, 4)))
        r = deepcopy(raw)
        r["couplings"]["q2_r1"] = Dict("type" => "capacitive", "between" => ["q2", "r1"], "g" => 0.01)
        s = ModelSpec(q2 = Charge(15, 4), r1 = Fock(4))
        r["elements"]["r1"]["f"] = Dict("value" => f01, "sigma" => 0.2)         # starts on resonance
        dd = parse_device(r)
        t = truth(dd, ((:r1, :f), f01 + 0.15, :freq))
        cal = calibrate(dd, dd, [measure(t, :f_r, :r1, OpPoint(), s, 1e-4)]; free = ["r1.f"], spec = s)
        @test estimate(cal, "r1.f").value ≈ f01 + 0.15 atol = 1e-3
        @test_throws AmbiguousLabel calibrate(dd, dd, cal.residuals[1:1] .|> x -> x.record;
                                              free = ["r1.f"], spec = s, nstart = 1)
    end

    @testset "twin: calibrate, commit, provenance" begin
        tw = open_twin(fixture_twin())
        s = ModelSpec(c1 = Charge(15, 4))
        go(; kw...) = calibrate(tw; free = ["c1.Ec", "c1.Ej_max"], spec = s, nuisance = Dict("c1.ng" => Profile(3)), kw...)
        cal = go()                                   # the fixture's alpha and f01 at c1_z = 0.012
        @test head(tw) == "design" && isempty(versions(tw))          # nothing written yet
        id = commit!(tw, cal; notes = "first")
        @test id == "v0001" == head(tw)
        info = version_info(tw, id)
        @test info["parent"] == "design" && length(info["records"]) == 1
        @test parse_spec(info["spec"]) == s
        @test reduce(hcat, info["summary"]["covariance"]) ≈ cal.covariance
        @test info["summary"]["nuisance"] == Dict("c1.ng" => "Profile(3)")
        dev = device(tw)
        @test param(dev, :c1, :Ec).source == "calib:v0001"
        @test predict(dev, :f01, :c1, OpPoint(; c1_z = 0.012, c1 = (ng = 0.25,)), s) ≈ 5.123 atol = 1e-3

        # calibrating again on the same records changes nothing: the prior is still the design
        again = go()
        @test again.base == "v0001"
        @test estimate(again, "c1.Ec").value ≈ estimate(cal, "c1.Ec").value rtol = 1e-6
        @test estimate(again, "c1.Ec").sigma ≈ estimate(cal, "c1.Ec").sigma rtol = 1e-3
        # taking the fitted version as the prior would count them twice
        @test occursin("twice", errmsg(() -> go(; prior = "v0001")))

        # a design edited after the fit invalidates it
        p = joinpath(tw.root, "design.toml")
        write(p, replace(read(p, String), "Ej_max      = 30.0" => "Ej_max      = 31.0"))
        @test occursin("has changed", errmsg(() -> commit!(tw, again)))
    end

    @testset "staged plan" begin
        r = deepcopy(raw)
        r["elements"]["q3"] = Dict("type" => "transmon", "Ec" => 0.20, "Ej" => Dict("value" => 12.0, "sigma" => 0.5), "ng" => 0.0)
        r["couplings"]["q2_q3"] = Dict("type" => "capacitive", "between" => ["q2", "q3"],
                                       "g" => Dict("value" => 0.004, "sigma" => 0.002))
        tw = init_twin(joinpath(mktempdir(), "t"), r)
        both = ModelSpec(q2 = Charge(12, 4), q3 = Charge(12, 4))
        t = truth(device(tw), ((:q3, :Ej), 12.4, :freq), ((:q2_q3, :g), 0.0052, :freq))
        import_records!(tw, "a", Dict("cooldown" => "CD1"), [measure(t, :f01, :q3, OpPoint(), both, 1e-4)])
        import_records!(tw, "b", Dict("cooldown" => "CD1"), [measure(t, :zz, [:q2, :q3], OpPoint(), both, 1e-6)])
        plan = joinpath(tw.root, "plan.toml")
        write(plan, """
            [[stage]]
            name = "q3"
            free = ["q3.Ej"]
            spec = { q2 = "Charge(12,4)", q3 = "Charge(12,4)" }
            records = { observable = "f01" }
            [[stage]]
            name = "coupling"
            free = ["q2_q3.g"]
            spec = { q2 = "Charge(12,4)", q3 = "Charge(12,4)" }
            records = { observable = "zz", target = ["q3", "q2"] }
            """)
        out = run_plan(tw, plan)
        @test first.(out) == ["q3", "coupling"]
        @test estimate(out[1].second, "q3.Ej").value ≈ 12.4 rtol = 1e-3
        @test estimate(out[2].second, "q2_q3.g").value ≈ 0.0052 rtol = 2e-2
        @test any(contains("q3.Ej"), out[2].second.notes)        # its uncertainty is not propagated
        @test occursin("whole result", errmsg(() -> commit!(tw, out[2].second)))
        id = commit!(tw, out)
        @test length(version_info(tw, id)["records"]) == 2       # both stages are on file
        @test param(device(tw), :q3, :Ej).source == param(device(tw), :q2_q3, :g).source == "calib:$id"

        # q3 fitted alone, then a coupling that moves it: the finished plan no longer fits q3
        import_records!(tw, "c", Dict("cooldown" => "CD1"), [rec(:T1, :q3, 2.0e4, 1e3),
                                                             measure(t, :f01, :q3, OpPoint(), both, 2e-6)])
        alone = ModelSpec(q3 = Charge(12, 4))
        stage(name, free, spec, filter; start = Dict()) = (; name, free, spec, filter, nuisance = Dict(), start, cooldown = nothing, nstart = 8)
        g = stage("coupling", ["q2_q3.g"], both, Dict("observable" => "zz"))
        out = run_plan(tw, [stage("q3 alone", ["q3.Ej"], alone, Dict("observable" => "f01")), g]; base = "design")
        bad = only(shifted_records(out))
        final = device(tw; version = "design")
        final = with_params(final, Dict((:q3, :Ej) => param(out[2].second.device, :q3, :Ej), (:q2_q3, :g) => param(out[2].second.device, :q2_q3, :g)))
        @test (bad.stage, bad.model, bad.record.observable) == ("q3 alone", "coupling", :f01)
        @test bad.final ≈ (predict(final, :f01, :q3, OpPoint(), both) - bad.record.value) / 2e-6 rtol = 1e-6
        @test occursin("no longer describes 1 record", errmsg(() -> commit!(tw, out)))
        # in one stage, chosen by element, it does; a smaller model later (T1) is another question
        joint = stage("joint", ["q3.Ej", "q2_q3.g"], both, Dict("elements" => ["q2", "q3"], "observable" => ["f01", "zz"]))
        out = run_plan(tw, [joint, stage("T1", ["q3.T1"], alone, Dict("observable" => "T1"); start = Dict("q3.T1" => 1e4))]; base = "design")
        @test length(out[1].second.residuals) == 3 && isempty(shifted_records(out))
        @test commit!(tw, out) == "v0002"
        # a Profile averages its fits; that alone is no shift
        import_records!(tw, "d", Dict("cooldown" => "CD1"), [measure(truth(d, ((:q1, :ng), 0.1, :none)), :f01, :q1,
            OpPoint(; q1_z = v), ModelSpec(q1 = Charge(12, 4)), 1e-6) for v in (-0.1, 0.0, 0.2)])
        prof = merge(stage("q1", ["q1.Ej_max"], ModelSpec(q1 = Charge(12, 4)), Dict("target" => "q1")),
                     (nuisance = Dict("q1.ng" => Profile(3)),))
        @test isempty(shifted_records(run_plan(tw, [prof]; base = "design")))
        write(plan, """
            [[stage]]
            free = ["q3.Ej"]
            spec = { q3 = "Charge(12,4)" }
            records = { target = "q3", elements = ["q3"] }
            """)
        @test occursin("not both", errmsg(() -> read_plan(plan)))
        write(plan, """
            [[stage]]
            free = ["q3.Ej"]
            spec = { q3 = "Charge(12,4)" }
            records = { observable = "f01", target = "q3" }
            """)

        st = read_plan(plan)
        @test occursin("count them twice", errmsg(() -> run_plan(tw, [st[1], st[1]])))
        @test occursin("no record matches", errmsg(() -> run_plan(tw, [merge(st[1], (filter = Dict("observable" => "alpha"),))])))
    end

    # A pair modelled without the resonator that dresses one member (2X2Q, 2026-12-28).
    @testset "a parameter that serves one stage only" begin
        r = deepcopy(raw)
        r["elements"]["q3"] = Dict("type" => "transmon", "Ec" => 0.20, "Ej" => Dict("value" => 12.0, "sigma" => 0.5), "ng" => 0.0)
        r["elements"]["rx"] = Dict("type" => "resonator", "f" => 5.6)
        r["couplings"]["q3_rx"] = Dict("type" => "capacitive", "between" => ["q3", "rx"], "g" => 0.05)
        r["couplings"]["q2_q3"] = Dict("type" => "capacitive", "between" => ["q2", "q3"],
                                       "g" => Dict("value" => 0.004, "sigma" => 0.002))
        tw = init_twin(joinpath(mktempdir(), "t"), r)
        with_r, pair = ModelSpec(q3 = Charge(12, 4), rx = Fock(4)), ModelSpec(q2 = Charge(12, 4), q3 = Charge(12, 4))
        full = ModelSpec(q2 = Charge(12, 4), q3 = Charge(12, 4), rx = Fock(4))
        t = truth(device(tw), ((:q3, :Ej), 12.4, :freq), ((:q2_q3, :g), 0.0052, :freq))
        import_records!(tw, "20260101-a", Dict("cooldown" => "CD1"), [measure(t, :f01, :q3, OpPoint(), with_r, 1e-5)])
        import_records!(tw, "20260102-b", Dict("cooldown" => "CD1"), [measure(t, :f01, :q3, OpPoint(), full, 1e-5),
                                                                      measure(t, :zz, [:q2, :q3], OpPoint(), full, 1e-6)])
        plan(locals) = (p = joinpath(tw.root, "plan.toml"); write(p, """
            [[stage]]
            name = "q3 with rx"
            free = ["q3.Ej"]
            spec = { q3 = "Charge(12,4)", rx = "Fock(4)" }
            records = { file = "20260101" }
            [[stage]]
            name = "pair"
            free = ["q3.Ej", "q2_q3.g"]
            $locals
            spec = { q2 = "Charge(12,4)", q3 = "Charge(12,4)" }
            records = { file = ["20260102"] }
            """); p)
        out = run_plan(tw, plan("locals = [\"q3.Ej\"]"))
        own, kept = estimate(out[2].second, "q3.Ej"), estimate(out[1].second, "q3.Ej")
        @test kept.value ≈ 12.4 rtol = 1e-4
        @test abs(own.value - kept.value) > 20 * kept.sigma              # it took up the resonator's shift
        @test own.prior.mean == 12.0 && own.prior.sigma == 0.5           # from the design, not from the first stage
        @test nominal(out[2].second.device, :q3, :Ej) == kept.value      # and the device keeps the first stage's
        @test estimate(out[2].second, "q2_q3.g").value ≈ 0.0052 rtol = 0.02
        @test isempty(shifted_records(out))
        @test occursin("this model only", sprint(show, MIME"text/plain"(), out[2].second))
        id = commit!(tw, out)
        @test nominal(device(tw), :q3, :Ej) == kept.value
        @test version_info(tw, id)["summary"]["stages"][2]["locals"] == ["q3.Ej"]
        # without it the pair stage overwrites the qubit, which the plan's own check catches
        @test occursin("no longer describes", errmsg(() -> commit!(tw, run_plan(tw, plan(""); base = "design"))))
        @test occursin("not a free parameter", errmsg(() -> run_plan(tw, plan("locals = [\"q2.Ej\"]"); base = "design")))
        d0 = device(tw; version = "design")
        @test occursin("every free parameter", errmsg(() -> calibrate(d0, d0, records(tw; observable = :zz);
            free = ["q2_q3.g"], locals = ["q2_q3.g"], spec = pair)))

        # devices drawn from the version: the spread of each parameter is its sigma, the local one is not drawn
        ds = sample_devices(tw, id, 4000; seed = 3)
        sd(v) = (m = sum(v) / length(v); sqrt(sum(abs2, v .- m) / (length(v) - 1)))
        for (c, n) in ((:q3, :Ej), (:q2_q3, :g))
            v = [nominal(x, c, n) for x in ds]
            @test sd(v) ≈ spread(param(device(tw), c, n)) rtol = 0.05
            @test sum(v) / length(v) ≈ nominal(device(tw), c, n) atol = 0.1 * sd(v)
        end
        @test nominal(sample_devices(tw, id, 1; seed = 3)[1], :q3, :Ej) == nominal(ds[1], :q3, :Ej)
        @test isempty(sample_devices(tw, "design", 0))
        # correlations: a fit that knows only one combination of two parameters
        cal = calibrate(tw; free = ["q3.Ej", "q2_q3.g"], spec = full, records = records(tw), base = id)
        id2 = commit!(tw, cal)
        ds = sample_devices(tw, id2, 4000)
        x, y = [nominal(z, :q3, :Ej) for z in ds], [nominal(z, :q2_q3, :g) for z in ds]
        c = cal.covariance[1, 2] / sqrt(cal.covariance[1, 1] * cal.covariance[2, 2])
        @test sum((x .- sum(x) / 4000) .* (y .- sum(y) / 4000)) / 3999 / (sd(x) * sd(y)) ≈ c atol = 0.05
    end

    @testset "how well a version describes its records" begin
        # a chip whose truth is known: q1 with its resonator, and q1 with q2 through a stage that has q1.Ej to itself
        truth = parse_device(TOML.parse("""
            [chip]
            name = "known"
            [elements.q1]
            type = "transmon"
            Ec = 0.2
            Ej = 16.0
            ng = 0.0
            [elements.q2]
            type = "transmon"
            Ec = 0.21
            Ej = 13.0
            ng = 0.0
            [elements.r1]
            type = "resonator"
            f = 6.5
            [couplings.q1_r1]
            type = "capacitive"
            between = ["q1", "r1"]
            g = 0.05
            [couplings.q1_q2]
            type = "capacitive"
            between = ["q1", "q2"]
            g = 0.006
            """))
        loose = with_params(truth, Dict((:q1, :Ej) => Param(Gaussian(15.0, 2.0), :freq), (:q1, :Ec) => Param(Gaussian(0.19, 0.02), :freq), (:q2, :Ej) => Param(Gaussian(12.5, 2.0), :freq)))
        raw = device_to_toml(loose)
        t2 = init_twin(joinpath(mktempdir(), "known"), raw)
        m1, m2 = ModelSpec(q1 = Charge(10, 4), r1 = Fock(3)), ModelSpec(q1 = Charge(10, 4), q2 = Charge(10, 3))
        put(file, rs...) = import_records!(t2, file, Dict("cooldown" => "cd1"), Record[Record(o, t, OpPoint(), v, s, "cd1", Dict{String,Any}()) for (o, t, v, s) in rs])
        see(o, t, m) = predict(truth, o, t, OpPoint(), m)
        put("a_single", (:f01, [:q1], see(:f01, :q1, m1), 1e-5), (:alpha, [:q1], see(:alpha, :q1, m1), 1e-5))
        put("b_pair", (:f01, [:q1], see(:f01, :q1, m2), 1e-5), (:f01, [:q2], see(:f01, :q2, m2), 1e-5))
        put("c_later", (:f01, [:q1], see(:f01, :q1, m1) + 2e-5, 1e-5), (:f01, [:q1], see(:f01, :q1, m1) + 2e-3, 1e-5), (:T2echo, [:q1], 1e4, 1e2), (:f_r, [:r1], see(:f_r, :r1, m1), 1e-5))
        @test [x.verdict for x in compare_records(t2, "design")] == [:unfitted, :unfitted, :unfitted, :unfitted, :unfitted, :unfitted, :none, :unfitted]
        plan = [(name = "alone", free = ["q1.Ec", "q1.Ej"], spec = m1, filter = Dict("file" => "a_"), nuisance = Dict(), start = Dict(), cooldown = nothing, nstart = 4),
                (name = "both", free = ["q1.Ej", "q2.Ej"], spec = m2, filter = Dict("file" => "b_"), nuisance = Dict(), start = Dict(), cooldown = nothing, nstart = 4, locals = ["q1.Ej"])]
        id = commit!(t2, run_plan(t2, plan))
        st = version_stages(t2, id)
        @test [s.name for s in st] == ["alone", "both"] && st[1].spec == m1 && st[2].locals == ["q1.Ej"] && st[2].files == ["b_pair.toml"]
        @test isempty(version_stages(t2, "design"))
        x = compare_records(t2, id)
        @test [c.stage for c in x] == [1, 1, 2, 2, 1, 1, 1, 1] && [c.fitted for c in x] == [true, true, true, true, false, false, false, false]
        # the pair's record of q1 only fits with the pair's own Ej of q1: the resonator shifts it by some MHz
        @test abs(see(:f01, :q1, m1) - see(:f01, :q1, m2)) > 1e-3
        @test [c.verdict for c in x] == [:fits, :fits, :fits, :fits, :fits, :off, :none, :fits]
        @test x[6].pull ≈ -200 atol = 5
        @test occursin("dephasing", x[7].problem) && isnan(x[7].predicted)
        # to first order the f01 is as well known as it was measured, although Ec and Ej are not
        f(d) = predict(d, :f01, :q1, OpPoint(), m1)
        @test linear_spread(f, t2, id) ≈ 1e-5 rtol = 0.2
        @test linear_spread(d -> [f(d), 2f(d)], t2, id) ≈ [1, 2] .* linear_spread(f, t2, id)
        @test linear_spread(f, t2, id; elements = [:q2]) == 0 && linear_spread(f, t2, "design") == 0
        # in the pair's model too: its own Ej of q1 makes up for whatever Ec of q1 is
        g(d) = predict(d, :f01, :q1, OpPoint(), m2)
        @test linear_spread(g, t2, id; stage = 2) ≈ 1e-5 rtol = 0.2
        @test linear_spread(d -> g(stage_device(d, st[2])), t2, id) > 5e-5                       # what mixing the two fits would give
        # a new record that is better known than the version is not held against it within the version's own error
        put("d_sharper", (:alpha, [:q1], see(:alpha, :q1, m1) + 2e-5, 1e-9))
        @test last(compare_records(t2, id)).verdict == :unsure
        # a version written before the stages listed their files: the file's targets tell its stage
        path = joinpath(t2.root, "versions", "$id.toml")
        old = TOML.parsefile(path)
        foreach(s -> delete!(s, "files"), old["version"]["summary"]["stages"])
        open(io -> TOML.print(io, old), path, "w")
        @test [c.stage for c in compare_records(t2, id)][1:4] == [1, 1, 2, 2]

        @test usual_spec(truth, :q1) == ModelSpec(q1 = Charge(15, 5), r1 = Fock(4))
        @test usual_spec(truth, [:q1, :q2]) == ModelSpec(q1 = Charge(12, 4), q2 = Charge(12, 4))
    end

    @testset "what calibrate refuses" begin
        recs = [rec(:f01, :q2, 4.9, 1e-3)]
        s = ModelSpec(q2 = Charge(10, 3))
        go(free; kw...) = errmsg(() -> calibrate(d, d, recs; free, spec = s, kw...))
        @test occursin("no parameter q2.Ex", go(["q2.Ex"]))
        @test occursin("starting value", go(["q2.T1"]))
        @test occursin("interval belief", go(["q2.Ec"]; nuisance = Dict("q2.Ej" => Profile(3))))
        @test occursin("both free and a nuisance", go(["q1.ng"]; nuisance = Dict("q1.ng" => Profile(3))))
        @test occursin("not a free parameter", go(["q2.Ec"]; start = Dict("q2.Ej" => 3.0)))
        @test occursin("no records", errmsg(() -> calibrate(d, d, Record[]; free = ["q2.Ec"], spec = s)))
    end

    # Found on the first real data (CrossV1 q4, 2026-12-12): f01 known to kHz makes the
    # Ec-Ej_max valley narrow and bent, and a symmetric SQUID puts d on its bound, where
    # the model is flat in d. The plain Levenberg-Marquardt step converged from no start.
    @testset "kHz records, bent valley, d at its bound" begin
        raw = TOML.parsefile(joinpath(FIXTURES, "twin_demo", "design.toml"))
        raw["elements"]["q1"]["d"] = Dict("range" => [0.0, 0.9])
        raw["elements"]["q1"]["Ec"]["sigma"] = 0.02
        prior = parse_device(raw)
        spec = ModelSpec(q1 = Charge(15, 3))
        truth = with_params(prior, Dict((:q1, :d) => Param(Fixed(0.0), :none), (:q1, :ng) => Param(Fixed(0.25), :none),
            (:q1, :Ej_max) => Param(Fixed(17.2), :freq), (:q1, :flux_offset) => Param(Fixed(0.011), :flux; scope = :cooldown)))
        base = with_params(prior, Dict((:q1, :ng) => Param(Fixed(0.25), :none)))
        recs = [Record(:f01, [:q1], OpPoint(; q1_z = v), predict(truth, :f01, :q1, OpPoint(; q1_z = v), spec),
                       3e-6, "CD1", Dict{String,Any}()) for v in -0.12:0.03:0.12]
        cal = calibrate(base, prior, recs; free = ["q1.Ec", "q1.Ej_max", "q1.flux_offset", "q1_z.M.q1", "q1.d"],
                        spec, start = Dict("q1.d" => 0.3))
        @test cal.agreeing >= 5                                 # the rest end in the mirror image
        @test cal.chi2_data < 0.1
        @test estimate(cal, "q1.flux_offset").value ≈ 0.011 atol = 1e-4
        @test estimate(cal, "q1_z.M.q1").value ≈ 0.8 atol = 2e-3
        @test estimate(cal, "q1.d").value < 0.05
    end

    # Found on 2X2Q (2026-12-28): with d at 0 the sigma of M left out that a larger d
    # comes with a larger M, and was 40 times too small.
    @testset "the uncertainty next to d = 0" begin
        raw = TOML.parsefile(joinpath(FIXTURES, "twin_demo", "design.toml"))
        raw["elements"]["q1"]["d"] = Dict("value" => 0.0, "sigma" => 0.3)
        raw["elements"]["q1"]["ng"] = 0.25
        prior = parse_device(raw)
        spec = ModelSpec(q1 = Charge(15, 3))
        truth = with_params(prior, Dict((:q1, :Ej_max) => Param(Fixed(17.2), :freq)))
        recs = [Record(:f01, [:q1], OpPoint(; q1_z = v), predict(truth, :f01, :q1, OpPoint(; q1_z = v), spec),
                       5e-4, "CD1", Dict{String,Any}()) for v in -0.14:0.035:0.14]
        others = ["q1.Ej_max", "q1.flux_offset", "q1_z.M.q1"]
        cal = calibrate(prior, prior, recs; free = [others; "q1.d"], spec)
        # independent: refit the others at fixed d, and weight by the likelihood
        ds = 0.0:0.05:0.9
        refit = [(b = with_params(prior, Dict((:q1, :d) => Param(Fixed(d), :none)));
                  calibrate(b, b, recs; free = others, spec, nstart = 1)) for d in ds]
        cost = [c.chi2_data + c.chi2_prior + (d / 0.3)^2 for (c, d) in zip(refit, ds)]
        w = exp.(-(cost .- minimum(cost)) ./ 2)
        w ./= sum(w)
        spread_(n) = (e = estimate(cal, n).value; sqrt(sum(w .* [(estimate(c, n).value - e)^2 + estimate(c, n).sigma^2 for c in refit])))
        @test estimate(cal, "q1.d").value < 1e-2
        @test estimate(cal, "q1_z.M.q1").sigma ≈ spread_("q1_z.M.q1") rtol = 0.3
        @test estimate(cal, "q1_z.M.q1").sigma > 10 * estimate(refit[1], "q1_z.M.q1").sigma
        @test isposdef(Symmetric(cal.covariance))
        # far from 0 it is the Laplace approximation, unchanged
        J = Inference._laplace([2.0 0.0; 0.0 4.0], [1.0, 1.0])[1]
        @test J ≈ [0.25 0; 0 0.0625]
        narrow = Inference._moments(y -> ((y - 0.5) / 1e-4)^2, 0.0, 1.0, 0.5)
        @test collect(narrow) ≈ [1e-8, 1e-8, 1e-8] rtol = 1e-3       # d(y^2) = 2 * 0.5 dy
    end

    # Found on 2X2Q: the priors put the coupler above the qubit and the data had it below.
    # The crossing in between has no dressed names, so no start above ever got there.
    @testset "starts on both sides of a crossing; no answer is not a crash" begin
        raw = TOML.parsefile(joinpath(FIXTURES, "twin_demo", "design.toml"))
        raw["elements"]["q1"]["ng"] = 0.0
        merge!(raw["elements"]["c1"], Dict("Ej_max" => Dict("value" => 35.0, "sigma" => 8.0), "ng" => 0.0,
                                           "flux_offset" => Dict("value" => 0.0, "sigma" => 0.25)))
        raw["couplings"]["q1_c1"]["g"] = Dict("value" => 0.04, "sigma" => 0.02)
        prior = parse_device(raw)
        spec = ModelSpec(q1 = Charge(12, 3), c1 = Charge(12, 3))
        truth = with_params(prior, Dict((:c1, :Ej_max) => Param(Fixed(20.0), :freq), (:q1_c1, :g) => Param(Fixed(0.05), :freq),
            (:c1, :flux_offset) => Param(Fixed(0.3), :flux; scope = :cooldown)))
        bias(v) = OpPoint(; q1_z = 0.0, c1_z = v)
        @test predict(truth, :f01, :c1, bias(0.0), ModelSpec(c1 = Charge(12, 3))) < 4.6 <
              predict(truth, :f01, :q1, bias(0.0), ModelSpec(q1 = Charge(12, 3))) < 5.4 <
              predict(prior, :f01, :c1, bias(0.0), ModelSpec(c1 = Charge(12, 3)))
        recs = [Record(:f01, [:q1], bias(v), predict(truth, :f01, :q1, bias(v), spec), 3e-6, "CD1", Dict{String,Any}())
                for v in -0.04:0.01:0.06]
        free = ["c1.Ej_max", "c1.flux_offset", "q1_c1.g"]
        cal = calibrate(prior, prior, recs; free, spec)
        @test cal.chi2_data < 1 && cal.agreeing >= 2
        @test abs(estimate(cal, "c1.flux_offset").value) ≈ 0.3 atol = 0.05
        # one start, exactly at half a flux quantum of the symmetric coupler: Ej = 0 there
        half = with_params(prior, Dict((:c1, :flux_offset) => Param(Fixed(0.5), :flux; scope = :cooldown)))
        @test_throws NotATransmon predict(half, :f01, :q1, bias(0.0), spec)
        @test occursin("vanishes", errmsg(() -> predict(half, :f01, :q1, bias(0.0), spec)))
        cal = calibrate(prior, prior, recs; free, spec, start = Dict("c1.flux_offset" => 0.5))
        @test cal.chi2_data < 1
        @test_throws NotATransmon calibrate(prior, prior, recs; free, spec, start = Dict("c1.flux_offset" => 0.5), nstart = 1)
    end
end

@testset "transmon_from" begin
    Ec, Ej = transmon_from(4.912, -0.215)
    @test Ec ≈ 0.1947 atol = 1e-4
    d = parse_device(Dict("elements" => Dict("t" => Dict("type" => "transmon", "Ec" => Ec, "Ej" => Ej, "ng" => 0.0))))
    E = local_model(d, :t, resolve(d, OpPoint()), Charge(20, 3)).E
    @test E[2] ≈ 4.912 atol = 1e-8
    @test E[3] - 2E[2] ≈ -0.215 atol = 1e-8
    @test occursin("alpha < 0", errmsg(() -> transmon_from(5.0, 0.2)))
end
