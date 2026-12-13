@testset "Devices" begin
    design = TOML.parsefile(joinpath(FIXTURES, "twin_demo", "design.toml"))
    d = parse_device(design)

    @testset "parse" begin
        @test d.chip == "DEMO"
        @test element_names(d) == [:c1, :q1, :q2, :r1]
        @test coupling_names(d) == [:q1_c1, :q1_r1]
        @test control_names(d) == [:c1_z, :q1_xy, :q1_z]
        @test element(d, :q1).type == "tunable_transmon"
        @test coupling(d, :q1_r1).between == (:q1, :r1)
        @test control(d, :q1_z) isa FluxLine
        @test control(d, :q1_xy) isa DriveLine

        @test nominal(d, :q1, :Ec) == 0.2
        @test nominal(d, :q1, :T1) == 25_000.0                    # us -> ns
        @test nominal(d, :r1, :kappa_ext) ≈ 0.0005                # MHz -> GHz
        @test param(d, :q1, :Ec).source == "EM:demo/q1_cap.toml@0000000"
        @test param(d, :q1, :T1).scope == :cooldown               # schema default
        @test param(d, :q1, :Ec).scope == :chip
        @test control(d, :q1_z).M[:q1].belief == Gaussian(0.8, 0.2)
        @test occursin("marginalize", errmsg(() -> nominal(d, :q1, :ng)))
        @test occursin("unknown", errmsg(() -> param(d, :q1, :Tphi)))
        @test occursin("no parameter", errmsg(() -> param(d, :q1, :Ej)))
    end

    @testset "validation" begin
        bad(f) = errmsg(() -> parse_device(f(deepcopy(design))))
        @test occursin("unknown parameter Ej_maxx",
                       bad(x -> (x["elements"]["q1"]["Ej_maxx"] = 1.0; x)))
        @test occursin("unknown type", bad(x -> (x["elements"]["q1"]["type"] = "fluxonium"; x)))
        @test occursin("missing `type`", bad(x -> (delete!(x["elements"]["q2"], "type"); x)))
        @test occursin("no element q9",
                       bad(x -> (x["couplings"]["q1_r1"]["between"] = ["q1", "q9"]; x)))
        @test occursin("not flux tunable",
                       bad(x -> (x["controls"]["q1_z"]["M"]["q2"] = 0.1; x)))
        @test occursin("unique", bad(x -> (x["controls"]["q2"] = Dict("type" => "flux_line",
                                                                       "M" => Dict("q1" => 1.0)); x)))
        @test occursin("unknown key", bad(x -> (x["extra"] = Dict(); x)))
        @test occursin("couple to itself",
                       bad(x -> (x["couplings"]["q1_r1"]["between"] = ["q1", "q1"]; x)))
    end

    @testset "require" begin
        @test require(d) === nothing
        msg = errmsg(() -> require(d, [:q1 => [:Tphi, :T1], :r1 => [:kappa_int]]))
        @test occursin("elements.q1.Tphi", msg) && occursin("elements.r1.kappa_int", msg)
        @test !occursin("T1,", msg)
        @test occursin("no parameter", errmsg(() -> require(d, [:q1 => [:Ej]])))
        partial = deepcopy(design)
        delete!(partial["elements"]["q2"], "Ej")
        @test occursin("elements.q2.Ej", errmsg(() -> require(parse_device(partial))))
    end

    @testset "round trip and hash" begin
        back = parse_device(device_to_toml(d))
        @test back == d
        @test content_hash(back) == content_hash(d)

        resourced = with_params(d, Dict((:q1, :Ec) => Param(Gaussian(0.2, 0.01), :freq;
                                                             source = "calib:v0009")))
        @test content_hash(resourced) == content_hash(d)          # source is provenance
        @test resourced != d

        changed = with_params(d, Dict((:q1, :Ec) => Param(Gaussian(0.19, 0.001), :freq)))
        @test content_hash(changed) != content_hash(d)
        @test nominal(changed, :q1, :Ec) == 0.19
        @test nominal(d, :q1, :Ec) == 0.2                          # original untouched
    end

    @testset "with_params on controls" begin
        u = with_params(d, Dict(
            (:q1_z, :M, :q1) => Param(Gaussian(0.75, 0.01), :flux_per_voltage; scope = :cooldown),
            (:q1_xy, :rabi_per_amp) => Param(Gaussian(0.048, 0.001), :freq; scope = :cooldown)))
        @test control(u, :q1_z).M[:q1].belief == Gaussian(0.75, 0.01)
        @test control(d, :q1_z).M[:q1].belief == Gaussian(0.8, 0.2)
        @test control(u, :q1_xy).rabi_per_amp.belief == Gaussian(0.048, 0.001)
        @test occursin("kind", errmsg(() -> with_params(d, Dict((:q1, :Ec) => Param(Fixed(1.0), :time)))))
        @test occursin("not a flux-tunable",
                       errmsg(() -> with_params(d, Dict((:q1_z, :M, :q2) => Param(Fixed(0.1), :flux_per_voltage)))))
    end
end
