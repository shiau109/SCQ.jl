@testset "Store and Cases" begin
    tw = open_twin(fixture_twin())
    spec = ModelSpec(q2 = Charge(10, 3))
    prov = provenance(tw, "design", spec)

    @testset "results carry units and provenance" begin
        path = joinpath(mktempdir(), "out", "r.h5")
        write_result(path, prov, Dict("f" => ([4.9, 5.0], "GHz"), "names" => (["a", "b"], "")); attrs = Dict("n" => 3))
        data, units, attrs = read_result(path)
        @test data["f"] == [4.9, 5.0] && units["f"] == "GHz" && data["names"] == ["a", "b"]
        @test attrs["n"] == 3 && attrs["version"] == "design" && attrs["spec"] == spec_string(spec)
        @test read_provenance(path) == prov
        @test prov.twin_hash == content_hash(device(tw))
        @test occursin("set by the store", errmsg(() -> write_result(path, prov, Dict(); attrs = Dict("spec" => "x"))))
        @test occursin("run the study first", errmsg(() -> read_result(joinpath(mktempdir(), "x.h5"))))
    end
    @testset "hash" begin
        h = params_hash(1.5, Dict("a" => 1, "b" => [1, 2]), spec)
        @test length(h) == 16 && h == params_hash(1.5, Dict("b" => [1, 2], "a" => 1), spec)
        @test h != params_hash(1.5000001, Dict("a" => 1, "b" => [1, 2]), spec)
        @test params_hash(device(tw)) != params_hash(with_params(device(tw), Dict((:q2, :Ec) => Param(Fixed(0.3), :freq))))
    end
    @testset "what a sweep may overwrite" begin
        dir = mktempdir()
        old, same, new = joinpath.(dir, ("old.h5", "same.h5", "new.h5"))
        write_result(old, prov, Dict(); attrs = Dict("params_hash" => "a"))
        write_result(same, prov, Dict(); attrs = Dict("params_hash" => "b"))
        files = [(old, "b"), (same, "b"), (new, "b")]
        @test plan_writes(files, "force") == Set([old, same, new])
        @test (@test_logs (:warn,) plan_writes(files, "skip")) == Set([new])
        ask(x) = plan_writes(files, "ask"; input = IOBuffer(x), output = devnull)
        @test ask("y\n") == Set([old, new]) && ask("\n") == Set([new])
        @test occursin("policy", errmsg(() -> plan_writes(files, "maybe")))
    end
    @testset "case" begin
        dir = mktempdir()
        task(extra = "") = write(joinpath(dir, "task.toml"), """
            [twin]
            path = "$(escape_string(tw.root))"
            [model]
            q1 = "Charge(10, 3)"
            [at]
            q1 = { ng = 0.2 }
            $extra""")
        task("[sweep]\nx = { min = 0, max = 1, length = 3 }\n[[w]]\na = 1\n")
        c = open_case(dir; sections = ("sweep", "w"))
        @test c.version == "design" && c.spec == ModelSpec(q1 = Charge(10, 3)) && c.op == OpPoint(; q1 = (ng = 0.2,))
        @test axis(section(c, "sweep"; required = ("x",))["x"], "x") == [0, 0.5, 1]
        @test only(table_array(c, "w"; required = ("a",)))["a"] == 1
        @test axis(2, "x") == [2.0] && axis([1, 2], "x") == [1.0, 2.0]
        @test at_point(c.op, :q1; flux = 0.1) == OpPoint(; q1 = (ng = 0.2, flux = 0.1))
        @test at_point(c.op, :q1; ng = 0.3) == OpPoint(; q1 = (ng = 0.3,))
        @test occursin("unknown key(s) w", errmsg(() -> open_case(dir; sections = ("sweep",))))
        @test occursin("unknown key(s) x", errmsg(() -> section(c, "sweep")))
        @test occursin("missing y", errmsg(() -> section(c, "sweep"; required = ("y",), optional = ("x",))))
        @test occursin("no task.toml", errmsg(() -> open_case(mktempdir())))
    end
end
