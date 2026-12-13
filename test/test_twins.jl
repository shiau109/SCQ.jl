@testset "Records and Twins" begin
    @testset "open and read" begin
        tw = open_twin(fixture_twin())
        @test head(tw) == "design"
        @test isempty(versions(tw))
        d = device(tw)
        @test d == device(tw; version = "design")
        @test d.chip == "DEMO"

        recs = records(tw)
        @test length(recs) == 2
        a = only(records(tw; observable = :alpha))
        @test a.target == [:c1]
        @test a.value ≈ -0.215 && a.sigma ≈ 0.0004              # MHz -> GHz
        @test a.cooldown == "CD3"
        @test a.at == OpPoint(; c1_z = 0.012)
        @test a.source["estimator"] == "pair_coupler_spectroscopy_zz"
        @test a.source["file"] == "20261201_DEMO_pair_coupler_spectroscopy_zz.toml"
        @test length(a.source["sha256"]) == 64
        @test length(records(tw; target = :c1, cooldown = "CD3")) == 2
        @test isempty(records(tw; cooldown = "CD4"))

        @test occursin("no design.toml", errmsg(() -> open_twin(mktempdir())))
    end

    @testset "import_records!" begin
        tw = open_twin(fixture_twin())
        r = Record(:f01, [:q1], OpPoint(; q1_z = 0.05), 4.9, 1e-4, "CD3", Dict{String,Any}())
        src = Dict("estimator" => "qubit_flux_arch", "run" => "DEMO_20261202", "cooldown" => "CD3")
        path = import_records!(tw, "20261202_DEMO_qubit_flux_arch", src, [r])
        @test isfile(path)
        back = only(records(tw; observable = :f01, target = :q1))
        @test back.value == 4.9 && back.sigma == 1e-4 && back.at == r.at
        @test back.source["run"] == "DEMO_20261202"
        @test occursin("never overwritten",
                       errmsg(() -> import_records!(tw, "20261202_DEMO_qubit_flux_arch", src, [r])))
        bad = Record(:f01, [:q9], OpPoint(), 4.9, 1e-4, "CD3", Dict{String,Any}())
        @test occursin("target q9", errmsg(() -> import_records!(tw, "x", src, [bad])))
        bad = Record(:f01, [:q1], OpPoint(; q9_z = 0.1), 4.9, 1e-4, "CD3", Dict{String,Any}())
        @test occursin("names q9_z", errmsg(() -> import_records!(tw, "y", src, [bad])))
        @test occursin("letters", errmsg(() -> import_records!(tw, "../x", src, [r])))
    end

    @testset "record validation" begin
        dir = mktempdir()
        write_bad(body) = (p = joinpath(dir, "r$(rand(UInt32)).toml"); write(p, body); p)
        p = write_bad("[source]\ncooldown = \"CD1\"\n[[record]]\nobservable = \"f99\"\ntarget = \"q1\"\nvalue = 1.0\nsigma = 0.1\n")
        @test occursin("unknown observable", errmsg(() -> read_record_file(p)))
        p = write_bad("[source]\ncooldown = \"CD1\"\n[[record]]\nobservable = \"f01\"\ntarget = \"q1\"\nvalue = 1.0\nsigma = 0.0\n")
        @test occursin("sigma must be > 0", errmsg(() -> read_record_file(p)))
        p = write_bad("[[record]]\nobservable = \"f01\"\ntarget = \"q1\"\nvalue = 1.0\nsigma = 0.1\n")
        @test occursin("no cooldown", errmsg(() -> read_record_file(p)))
        p = write_bad("[source]\ncooldown = \"CD1\"\n[[record]]\nobservable = \"f01\"\ntarget = \"q1\"\nvalue = 1.0\n")
        @test occursin("missing `sigma`", errmsg(() -> read_record_file(p)))
    end

    @testset "commit!" begin
        tw = open_twin(fixture_twin())
        d0 = device(tw)
        recs = records(tw; target = :c1)
        d1 = with_params(d0, Dict(
            (:c1, :Ec) => Param(Gaussian(0.2071, 0.0004), :freq; source = "calib:test"),
            (:c1_z, :M, :c1) => Param(Gaussian(1.05, 0.01), :flux_per_voltage;
                                      source = "calib:test", scope = :cooldown)))
        id = commit!(tw, d1; method = "test", records = recs, spec = "c1=Charge(ncut=20)",
                     summary = Dict("chi2_red" => 1.1))
        @test id == "v0001"
        @test head(tw) == "v0001"
        @test versions(tw) == ["v0001"]
        @test device(tw) == d1
        @test device(tw; version = "design") == d0

        info = version_info(tw, "v0001")
        @test info["parent"] == "design"
        @test info["method"] == "test"
        @test info["hash"] == content_hash(d1)
        @test info["prior"] == content_hash(d0)
        @test info["summary"]["chi2_red"] == 1.1
        @test only(info["records"]) == "20261201_DEMO_pair_coupler_spectroscopy_zz.toml#" *
                                        recs[1].source["sha256"]

        id2 = commit!(tw, d0; method = "test", set_head = false)
        @test id2 == "v0002"
        @test head(tw) == "v0001"
        @test version_info(tw, "v0002")["parent"] == "v0001"
        set_head!(tw, "v0002")
        @test device(tw) == d0
        @test_throws ArgumentError set_head!(tw, "v0099")
        @test_throws ArgumentError commit!(tw, d0; method = "test", parent = "v0099")

        # A version file edited by hand no longer matches its hash.
        path = joinpath(tw.root, "versions", "v0001.toml")
        text = read(path, String)
        @test occursin("0.2071", text)
        write(path, replace(text, "0.2071" => "0.2072"))
        @test occursin("never edited", errmsg(() -> device(tw; version = "v0001")))

        # Reopening sees the same state.
        tw2 = open_twin(tw.root)
        @test head(tw2) == "v0002" && versions(tw2) == ["v0001", "v0002"]
    end

    @testset "init_twin" begin
        design = TOML.parsefile(joinpath(FIXTURES, "twin_demo", "design.toml"))
        dir = joinpath(mktempdir(), "new_twin")
        tw = init_twin(dir, design)
        @test head(tw) == "design"
        @test device(tw) == parse_device(design)
        @test occursin("initialized once", errmsg(() -> init_twin(dir, design)))
        broken = deepcopy(design)
        broken["elements"]["q1"]["Ecc"] = 0.2
        @test_throws ArgumentError init_twin(joinpath(mktempdir(), "b"), broken)
    end
end
