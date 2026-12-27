using HDF5, LinearAlgebra

# Every study runs on a small version of its bundled example, in a temporary directory, through the
# same entry its run.jl uses. The numbers checked are ones a wrong unit or a wrong frame would break.
@testset "studies" begin
    ROOT = joinpath(@__DIR__, "..")
    for s in ("transmon_spectrum", "qr_coupling", "qq_coupling", "transfer", "readout_pulse_shaping", "floquet_hybridization", "mist")
        include(joinpath(ROOT, "studies", s, "workflow.jl"))
    end
    "A copy of a bundled case, with its device path made absolute and text replaced."
    function copy_case(study, example, edits...)
        dir = mktempdir()
        text = read(joinpath(ROOT, "studies", study, example, "task.toml"), String)
        text = replace(text, "../../../devices" => replace(abspath(joinpath(ROOT, "devices")), "\\" => "/"))
        for (a, b) in edits
            occursin(a, text) || error("$study/$example no longer contains $(repr(a))")
            text = replace(text, a => b)
        end
        write(joinpath(dir, "task.toml"), text)
        return dir
    end
    result(path) = first(read_result(path))

    @testset "every device and every task of the repository parses" begin
        for d in readdir(joinpath(ROOT, "devices"); join = true)
            isdir(d) && @test open_twin(d) isa Twin
        end
        for (dir, _, files) in walkdir(joinpath(ROOT, "studies")), f in files
            endswith(f, ".toml") || continue
            t = TOML.parsefile(joinpath(dir, f))
            @test parse_spec(t["model"]) isa ModelSpec
        end
    end
    @testset "transmon_spectrum" begin
        r = result(TransmonSpectrum.run_case(copy_case("transmon_spectrum", "example")))
        @test size(r["levels"]) == (5, 11)
        @test r["levels"][2:3, end] ≈ r["levels_duffing"][2:3, end] rtol = 1e-9        # matched at f01 and alpha
        @test r["levels"][2, end] ≈ 0.200535 * (sqrt(8 * 120) - 1) rtol = 0.01
    end
    @testset "qr_coupling" begin
        r = result(QRCoupling.run_case(copy_case("qr_coupling", "example", "Fock(30)" => "Fock(10)", "photons   = 5" => "photons   = 2")))
        @test r["resonator_step"][1, 1] ≈ 4.912314931 atol = 1e-7                      # the paper's dressed frequency
    end
    @testset "qq_coupling" begin
        r = result(QQCoupling.run_case(copy_case("qq_coupling", "example", "min = 3.2, max = 4.4, length = 61" => "min = 4.3, max = 4.4, length = 2")))
        @test r["zz"] ≈ r["zz_perturbative"] rtol = 0.1
        @test r["f01_a"] ≈ [4.3, 4.4]
    end
    @testset "transfer" begin
        r = result(Transfer.run_case(copy_case("transfer", "example_steps", "Fock(4)" => "Fock(2)")))
        at(e) = r["expect"][findfirst(==(e), r["labels"]), end]
        @test at("q3") > 0.97 && at("q1") < 0.01
        r = result(Transfer.run_case(copy_case("transfer", "example_repeat", "Fock(4)" => "Fock(2)", "t_end       = 480.0" => "t_end = 60.0",
            "t_start  = 200.0" => "t_start = 0.0", "width    = 64.0" => "width = 12.5", "period   = 80.0" => "period = 20.0",
            "count    = 3" => "count = 2", "min = 4.0, max = 6.0, length = 9" => "min = 4.5, max = 5.0, length = 2")))
        q1 = r["saved_expect"][findfirst(==("q1"), r["elements"]), :, :]
        @test q1[1, 2] < 0.02 && q1[2, 2] > 0.8 && all(>(0.95), q1[:, 1])              # swapped and back; or parked
        rho = r["saved_re"][:, :, 1, 2] .+ im .* r["saved_im"][:, :, 1, 2]
        @test real(sum(diag(rho))) ≈ 1 atol = 1e-6
        bad = copy_case("transfer", "example_gates", "dissipation = true" => "disipation = true")
        @test occursin("disipation", errmsg(() -> Transfer.run_case(bad)))
    end
    @testset "readout_pulse_shaping" begin
        r = result(ReadoutPulse.run_case(copy_case("readout_pulse_shaping", "example", "dt        = 0.5" => "dt = 1.0")))
        @test maximum(r["field_re"][1, :] .^ 2 .+ r["field_im"][1, :] .^ 2) ≈ 2218.55 rtol = 1e-5    # SCQ.jl 712a1b3
    end
    @testset "floquet_hybridization" begin
        dir = copy_case("floquet_hybridization", "example", "amp_step  = 0.04" => "amp_step = 0.12")
        r = result(@test_logs (:warn,) match_mode = :any FloquetHybridization.run_case(dir))
        @test size(r["theta"]) == (5, 6, 1, 1, 2) && maximum(abs, r["theta"][1, :, :, :, :]) < 1e-6
        @test 1e-4 < r["theta"][end, 1, 1, 1, 2] < 0.1
    end
    @testset "mist" begin
        S = MIST.MISTStorage
        dir = copy_case("mist", "example", "\"force\"" => "\"skip\"", "[\"adiabatic\"]" => "[\"adiabatic\", \"bare\"]")
        list = MIST.run_case(dir)
        file = joinpath(only(readdir(list; join = true)), "populations.h5")
        r = S.read_populations(file)
        @test r.n_bar[1][end] ≈ 12.5 rtol = 0.01
        @test r.pops[1]["adiabatic"][end, 1] > 0.999
        for ref in ("adiabatic", "bare")
            @test sum(r.pops[2][ref]; dims = 2) ≈ ones(length(r.times)) atol = 1e-4
        end
        # nothing is recomputed, and a changed window recomputes the sweep but not the Floquet basis
        old = mtime(file)
        MIST.run_case(dir)
        @test mtime(file) == old
        k = MIST.read_case(dir)
        k2 = merge(k, (; times = k.times[1:end-10]))
        @test MIST.floquet_hash(k, [0.0], [0.0]) == MIST.floquet_hash(k2, [0.0], [0.0])
        @test MIST.result_hash(k) != MIST.result_hash(k2)
        @test MIST.amp_grid(0.25, 0.1) ≈ [0, 0.1, 0.2, 0.3] && MIST.amp_grid(0.2, 0.1) ≈ [0, 0.1, 0.2]
        # a file of the previous generation (angular frequencies)
        path = joinpath(mktempdir(), "populations.h5")
        h5open(path, "w") do f
            HDF5.attributes(f)["n_g"], HDF5.attributes(f)["transmission_amp"] = 0.25, 0.02
            f["times"], f["n_bar_g"], f["n_bar_e"] = [0.0, 1.0], [1.0, 2.0], [3.0, 4.0]
            foreach(s -> f["init_0$s/bare/floquet_pops"] = ones(2, 3), 0:1)
        end
        o = S.read_populations(path)
        @test o.point.ng == 0.25 && o.point.eps ≈ 0.02 / 2pi && o.n_bar[2] == [3, 4] && S.references_in(path) == ["bare"]
    end
end
