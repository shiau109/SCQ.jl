# SCQ.jl test suite. Run with `julia --project=. -e 'using Pkg; Pkg.test()'`
# or, faster in a warm session, `include("test/runtests.jl")`.

using Test
using SCQ
using SCQ.Params, SCQ.Devices, SCQ.Controls, SCQ.Records, SCQ.Twins
using TOML

const FIXTURES = joinpath(@__DIR__, "fixtures")

"""A fresh copy of a fixture twin in a temporary directory (tests may write to it)."""
function fixture_twin(name::AbstractString = "twin_demo")
    dst = joinpath(mktempdir(), name)
    cp(joinpath(FIXTURES, name), dst)
    return dst
end

"""The message of the error `f()` throws (fails the test if it throws nothing)."""
function errmsg(f)
    try
        f()
    catch err
        return sprint(showerror, err)
    end
    error("expected an error, none was thrown")
end

include("reference.jl")

@testset "SCQ" begin
    @testset "package" begin
        @test isempty(Test.detect_ambiguities(SCQ))
    end
    for f in ("params", "devices", "controls", "twins", "models", "observables", "inference",
              "importers", "fields", "floquet", "dynamics", "store", "studies")
        include("test_$f.jl")
    end
end
