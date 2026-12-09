@testset "Params" begin
    @testset "beliefs" begin
        @test nominal(Fixed(1.5)) == 1.5
        @test nominal(Gaussian(2.0, 0.1)) == 2.0
        @test !hasnominal(Interval(0, 0.5))
        @test occursin("marginalize", errmsg(() -> nominal(Interval(0, 0.5); name = "elements.q1.ng")))
        @test occursin("elements.q1.ng", errmsg(() -> nominal(Interval(0, 0.5); name = "elements.q1.ng")))
        @test spread(Interval(0, 1)) ≈ 1 / sqrt(12)
        @test_throws ArgumentError Gaussian(1.0, -0.1)
        @test_throws ArgumentError Interval(1.0, 0.0)
        @test_throws ArgumentError Fixed(NaN)
    end

    @testset "units" begin
        @test to_canonical(215, "MHz", :freq) ≈ 0.215
        @test to_canonical(25, "us", :time) == 25_000.0
        @test to_canonical(12, "mV", :voltage) ≈ 0.012
        @test to_canonical(0.8, "Phi0/mV", :flux_per_voltage) ≈ 800.0
        @test occursin("angular", errmsg(() -> to_canonical(1.26, "rad/ns", :freq)))
        @test occursin("accepted", errmsg(() -> to_canonical(1.0, "us", :freq)))
    end

    @testset "parse_param" begin
        p = parse_param(0.2, :freq, :chip)
        @test p.belief == Fixed(0.2) && p.kind == :freq && p.scope == :chip && p.source == ""

        p = parse_param(Dict("value" => 215, "sigma" => 2, "unit" => "MHz", "source" => "EM:x@1"),
                        :freq, :chip)
        @test p.belief isa Gaussian
        @test p.belief.mean ≈ 0.215 && p.belief.sigma ≈ 0.002
        @test p.source == "EM:x@1"

        p = parse_param(Dict("range" => [0.0, 0.5]), :none, :cooldown)
        @test p.belief == Interval(0.0, 0.5) && p.scope == :cooldown

        p = parse_param(Dict("value" => 1.0, "scope" => "cooldown"), :freq, :chip)
        @test p.scope == :cooldown

        where = "elements.q1.Ec"
        @test occursin(where, errmsg(() -> parse_param(Dict("valu" => 1.0), :freq, :chip; where)))
        @test occursin("sigma", errmsg(() -> parse_param(Dict("value" => 1.0, "sigma" => -1), :freq, :chip; where)))
        @test occursin("not both", errmsg(() -> parse_param(Dict("value" => 1.0, "range" => [0, 1]), :freq, :chip)))
        @test occursin("lo <= hi", errmsg(() -> parse_param(Dict("range" => [1, 0]), :freq, :chip)))
        @test occursin("scope", errmsg(() -> parse_param(Dict("value" => 1.0, "scope" => "run"), :freq, :chip)))
        @test occursin("angular", errmsg(() -> parse_param(Dict("value" => 1.26, "unit" => "rad/ns"), :freq, :chip; where)))
        @test_throws ArgumentError parse_param(true, :none, :chip)
        @test_throws ArgumentError parse_param("0.2", :freq, :chip)
        @test_throws ArgumentError parse_param(Dict("sigma" => 0.1), :freq, :chip)
    end

    @testset "round trip and canonical string" begin
        for p in (Param(Fixed(0.2), :freq; source = "a"),
                  Param(Gaussian(0.2, 0.01), :freq; scope = :cooldown),
                  Param(Interval(0, 0.5), :none; scope = :cooldown))
            @test parse_param(param_to_toml(p), p.kind, :chip) == p
        end
        a = Param(Gaussian(0.2, 0.01), :freq; source = "EM:a@1")
        b = Param(Gaussian(0.2, 0.01), :freq; source = "calib:v0002")
        @test canonical_string(a) == canonical_string(b)          # source is provenance
        @test canonical_string(a) != canonical_string(Param(Gaussian(0.2, 0.02), :freq))
    end
end
