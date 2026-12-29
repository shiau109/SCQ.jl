using HDF5, LinearAlgebra

# Every study runs on a small version of its bundled example, in a temporary directory, through the
# same entry its run.jl uses. The numbers checked are ones a wrong unit or a wrong frame would break.
@testset "studies" begin
    ROOT = joinpath(@__DIR__, "..")
    for s in ("transmon_spectrum", "qr_coupling", "qq_coupling", "transfer", "readout_pulse_shaping", "floquet_hybridization", "mist", "cz_gate", "bias_sweep")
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
            endswith(f, ".toml") && f != "study.toml" || continue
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
    @testset "bias_sweep" begin
        r = result(BiasSweep.run_case(copy_case("bias_sweep", "example", "length = 61" => "length = 4")))
        d = device(open_twin(joinpath(ROOT, "devices", "pair_with_coupler")))
        m, op = ModelSpec(q1 = Charge(12, 4), q2 = Charge(12, 4), c = Charge(12, 3)), OpPoint(c_z = 0.1)
        @test r["questions"] == ["zz q1 q2", "f01 q1", "f01 q2"] && r["units"] == ["GHz", "GHz", "GHz"] && r["x"][2] ≈ 0.1
        @test r["values"][:, 2] ≈ [predict(d, :zz, [:q1, :q2], op, m), predict(d, :f01, :q1, op, m), predict(d, :f01, :q2, op, m)]
        r = result(BiasSweep.run_case(copy_case("bias_sweep", "example", "line   = \"c_z\"  " => "ng = \"q1\"", "max = 0.3, length = 61" => "max = 0.5, length = 3")))
        @test r["values"][2, 1] != r["values"][2, 3] && isapprox(r["values"][2, 1], r["values"][2, 3]; rtol = 1e-4)
        # half a flux quantum of a symmetric coupler: no transmon there, and no number
        d2 = with_params(d, Dict((:c, :d) => Param(Fixed(0.0), :none)))
        half = (0.5 - nominal(d2, :c, :flux_offset)) / nominal(d2.controls[:c_z].M[:c])
        @test all(isnan, BiasSweep.ask_all(d2, OpPoint(c_z = half), m, [(:f01, [:q1])]))
        bad(a, b) = errmsg(() -> BiasSweep.read_case(copy_case("bias_sweep", "example", a => b)))
        @test occursin("unknown observable f10", bad("\"f01 q1\"", "\"f10 q1\"")) && occursin("q7 is not in [model]", bad("\"f01 q1\"", "\"f01 q7\""))
        @test occursin("not a flux line", bad("\"c_z\"", "\"d_z\"")) && occursin("give line", bad("line   = \"c_z\"", "line = \"c_z\"\nng = \"q1\""))
    end
    @testset "qr_coupling" begin
        r = result(QRCoupling.run_case(copy_case("qr_coupling", "example", "Fock(30)" => "Fock(10)", "photons   = 5" => "photons   = 2")))
        @test r["resonator_step"][1, 1] ≈ 4.912314931 atol = 1e-7                      # the paper's dressed frequency
    end
    @testset "[anchor] in any study" begin
        text = "[pair]" => "[anchor]\nq1 = 4.8\n\n[pair]"
        c = QRCoupling.read_case(copy_case("qr_coupling", "example", "Fock(30)" => "Fock(6)", text)).c
        @test predict(c.device, :f01, :q1, c.op, c.spec) ≈ 4.8 atol = 1e-9
        @test only(c.moved).parameter == :Ej && c.version == "design" && isempty(QRCoupling.read_case(copy_case("qr_coupling", "example")).c.moved)
        # the results name the version, which the anchor has not changed
        @test case_provenance(c).twin_hash == content_hash(device(c.twin))
        @test_throws "unknown key(s) q7" QRCoupling.read_case(copy_case("qr_coupling", "example", "[pair]" => "[anchor]\nq7 = 4.8\n\n[pair]"))
        @test_throws "expected a frequency" QRCoupling.read_case(copy_case("qr_coupling", "example", "[pair]" => "[anchor]\nq1 = \"4.8\"\n\n[pair]"))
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
    @testset "cz_gate" begin
        dir = copy_case("cz_gate", "example")
        r = result(CZGate.run_case(dir))
        k = CZGate.read_case(dir)
        dev = k.c.device
        @test [predict(dev, :f01, e, k.op, k.spec) for e in (:q1, :q2)] ≈ [5.18, 4.67] atol = 1e-9      # its [anchor]
        @test length(k.c.moved) == 2 && content_hash(first(anchored(k.c, device(k.c.twin)))) == content_hash(dev)
        @test r["gate_on_edge"] == 0 && r["gate_kept"] > 0.99 && abs(abs(r["gate_phase"]) - pi) < 0.05
        # the edges take coupling time away, so the coupler goes further than for the square pulse
        @test abs(r["gate"][2]) > abs(r["square"][2])
        # one swing: |11> comes back after the whole pulse and is in |2,0> after half of it. The sudden
        # switching costs a few percent to the coupler, which the edges below do not
        idle = CZGate.pulsed(k, dev, 0.0, 0.0)
        v = idle.V[:, dressed_index(idle, Dict(:q1 => 1, :q2 => 1))[1]]
        @test CZGate.returned(k, dev, v, r["square"]..., 48.0) > 0.9
        @test CZGate.returned(k, dev, v, r["square"]..., 24.0) < 0.05

        # the same pulses through the Schrodinger equation of SCQ.Dynamics
        s, T, edge = Schedule(), 48.0, 8.0
        for (e, m, a) in ((:q1, 1.1, r["gate"][1]), (:c, 1.3, r["gate"][2]))
            modulate!(s, e, t -> m * a * CZGate.height(clamp(t, 0, T), T, edge))
        end
        m = time_model(dev, k.op, k.spec, s, 0:0.5:T)
        names = (Dict{Symbol,Int}(), Dict(:q2 => 1), Dict(:q1 => 1), Dict(:q1 => 1, :q2 => 1))
        a = map(names) do l
            col, E = dressed_index(idle, l)[1], dressed_energy(idle, l)
            psi = evolve(m, l, 0:0.5:T; observables = [one(zeros(36, 36))], save_at = [T], dressed = true).states[1]
            # the solver starts from an eigenvector of its own; its sign drops out of |a| but not of the phase
            start = diagonalize(m.sys).V[:, dressed_index(diagonalize(m.sys), l)[1]]
            dot(start, psi[:, 1]) * cis(2pi * E * T)
        end
        @test abs2(a[4]) ≈ r["gate_kept"] atol = 2e-3
        @test abs2(a[3]) ≈ r["gate_kept_moving"] atol = 2e-3
        @test abs(rem2pi(angle(a[4] * a[1] / (a[2] * a[3])) - r["gate_phase"], RoundNearest)) < 0.02

        weak = copy_case("cz_gate", "example", "max = -0.24, length = 23" => "max = -0.03, length = 2")
        @test occursin("splitting stays below", errmsg(() -> CZGate.run_case(weak)))
        far = copy_case("cz_gate", "example", "[0.0, 0.25]" => "[0.0, 0.05]")
        @test occursin("do not cross", errmsg(() -> CZGate.run_case(far)))
    end
    @testset "cz_gate on real lines" begin
        Z = CZGate
        dir = copy_case("cz_gate", "example_lines")
        k = Z.read_case(dir)
        dev, idle = k.c.device, Z.pulsed(k, k.c.device, 0.0, 0.0)

        # one tail against its closed form, during a square pulse of 48 ns and after it, on a line 3 ns late
        A, tau, T = -0.1, 40.0, 48.0
        l, one_ = Z.Line(3.0, [(A, tau)]), Z.Pulse1(1.0, 0.0, T, 0.0)
        @test Z.arrives(l, [one_], [2.9, 23.0, 71.0]) ≈ [0, 1 + A * exp(-20 / tau), A * (exp(-68 / tau) - exp(-20 / tau))] atol = 2e-4
        # the counter pulse that leaves no flux of this tail; a slow tail wants equal areas
        cancel(L, u) = (1 - exp(-T / u)) * exp(-L / u) / (1 - exp(-L / u))
        for u in (40.0, 4000.0)
            y = Z.arrives(Z.Line(0.0, [(A, u)]), [one_, Z.Pulse1(-cancel(24.0, u), T, 24.0, 0.0)], [80.0, 150.0])
            @test maximum(abs, y) < 2e-4
        end
        @test cancel(24.0, 4000.0) ≈ T / 24 rtol = 0.02

        r = result(Z.run_case(dir))
        q, c = r["gate"]
        @test r["gate_kept"] > 0.98 && size(r["after_own_moving"]) == (4, 2) && size(r["scan_own"]) == (2, 3, 2, 2)
        # the moving member rises slowly, so a coupler pulse at the same time as its own comes too early
        @test r["delay_kept"][1] < r["delay_kept"][2] - 0.05
        r0 = result(Z.run_case(copy_case("cz_gate", "example")))
        @test abs(q) > 1.01 * abs(r0["gate"][1])                    # and it has not arrived in full by then

        # the same pulses, as they arrive, through the Schrodinger equation of SCQ.Dynamics
        t0, t1 = Z.opens(k), Z.closes(k)
        ts = collect(t0:0.05:t1)
        s = Schedule()
        for (e, m, y) in ((:q1, 1.1, Z.arrives(k.mline, Z.gate_pulses(k, q), ts)), (:c, 1.3, Z.arrives(k.cline_, Z.coupler_pulses(k, c), ts)))
            modulate!(s, e, t -> (x = clamp((t - t0) / 0.05 + 1, 1, length(ts) - 1e-9); i = floor(Int, x); m * (y[i] + (x - i) * (y[i+1] - y[i]))))
        end
        m = time_model(dev, k.op, k.spec, s, t0:0.5:t1)
        sp = diagonalize(m.sys)
        a = map((Dict{Symbol,Int}(), Dict(:q2 => 1), Dict(:q1 => 1), Dict(:q1 => 1, :q2 => 1))) do lv
            psi = evolve(m, lv, t0:0.5:t1; observables = [one(zeros(36, 36))], save_at = [t1], dressed = true).states[1]
            dot(sp.V[:, dressed_index(sp, lv)[1]], psi[:, 1]) * cis(2pi * dressed_energy(sp, lv) * (t1 - t0))
        end
        @test abs2(a[4]) ≈ r["gate_kept"] atol = 3e-3
        @test abs(rem2pi(angle(a[4] * a[1] / (a[2] * a[3])) - r["gate_phase"], RoundNearest)) < 0.03

        # the extra own phase is the extra frequency the flux left behind gives the bare transmon, to first order
        f(v) = predict(dev, :f01, :q1, OpPoint(merge(k.op.settings, Dict{Symbol,Any}(:q1_z => v))), ModelSpec(q1 = Charge(10, 3)))
        gap, dt = 16.0, 0.25
        at(p) = Z.arrives(k.mline, p, t0:dt:t1)
        before, gate = Z.gate_pulses(k, q; start = -(k.length + gap)), Z.gate_pulses(k, q)
        extra = -2pi * dt * sum(f(x + y) - f(x) - f(y) + f(0.0) for (x, y) in zip(at(before), at(gate)))
        @test extra > 0.05
        @test Z.after(k, dev, idle, q, c, gap; kind = "qubit").own_moving ≈ extra rtol = 0.1
        ideal = merge(k, (; mline = Z.IDEAL, cline_ = Z.IDEAL, settle = 0.0))
        @test maximum(abs, Z.after(ideal, dev, idle, r0["gate"]..., gap; kind = "qubit")[(:own_moving, :own_other, :phase)]) < 1e-3

        # a counter pulse only adds phase: it takes the memory away and leaves the gate as it was
        with = result(Z.run_case(copy_case("cz_gate", "example_lines", "# [counter]" => "[counter]", "# ratio  = 0.7" => "ratio  = 0.7",
                                           "# length = 24" => "length = 24", "# edge   = 2" => "edge   = 2", "delays  =" => "#")))
        @test maximum(abs, with["after_own_moving"][2, :]) < 0.4 * maximum(abs, r["after_own_moving"][2, :])
        @test abs(with["gate_kept"] - r["gate_kept"]) < 5e-3 && abs(abs(with["gate_phase"]) - pi) < 0.05

        bad(p...) = errmsg(() -> Z.read_case(copy_case("cz_gate", "example_lines", p...)))
        @test occursin("a tail is", bad("[-0.02, 130.0]" => "[-0.02, 0.0]"))
        @test occursin("must not be negative", bad("gaps   = [16, 64]" => "gaps = [-4, 16]"))
        @test occursin("[after] first", bad("\"coupler\"]" => "\"readout\"]"))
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
