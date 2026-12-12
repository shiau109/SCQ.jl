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

# The old numerical fit, used as a reference only.
module OldFit
    include(joinpath(@__DIR__, "..", "studies", "duffing_to_transmon", "workflow.jl"))
    using .DuffingToTransmonStudy: fit_transmon_params
end

@testset "SCQ" begin
    @testset "twin" begin
        include("twin/test_params.jl")
        include("twin/test_devices.jl")
        include("twin/test_controls.jl")
        include("twin/test_twins.jl")
        include("twin/test_models.jl")
        include("twin/test_observables.jl")
        include("twin/test_inference.jl")
        include("twin/test_importers.jl")
    end
end
