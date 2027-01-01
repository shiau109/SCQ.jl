using HDF5, LinearAlgebra
using QuantumToolbox: tensor, destroy, qeye, basis, projection, mesolve, sesolve, Qobj, QobjEvo

# Every study runs on a small version of its bundled example, in a temporary directory, through the
# same entry its run.jl uses. The numbers checked are ones a wrong unit or a wrong frame would break.
@testset "studies" begin
    ROOT = joinpath(@__DIR__, "..")
    for s in ("transmon_spectrum", "qr_coupling", "qq_coupling", "transfer", "readout_pulse_shaping", "floquet_hybridization", "mist", "cz_gate", "bias_sweep", "idle_points", "trotter_chain", "readout_neighbours", "readout_limit")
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
    @testset "trotter_chain" begin
        C = TrotterChain
        # one short step against the master equation of SCQ.Dynamics: the same pulses, one after another
        dir = copy_case("trotter_chain", "example", "Duffing(3)" => "TwoLevel()", "width        = 40.0 " => "width        = 12.0 ",
            "gap          = 20.0" => "gap          = 4.0", "width    = 132.0" => "width    = 24.0", "extra = 20.0" => "extra = 6.0")
        k = C.read_case(dir)
        k.run["slice"] = 0.5
        dev, fluxes, got = C.set_swaps(k, k.c.device, (0.52, 0.30))
        @test got ≈ [0.52, 0.30] rtol = 1e-4
        sys = assemble(dev, k.c.op, k.c.spec; dissipation = true)
        S = C.rest_map(k, dev, sys, 6.0) * C.reset_map(k, dev, sys, k.rs["freq"], k.rs["flux_amp"]) * C.swaps_map(k, dev, fluxes, sys)
        s = Schedule()
        for (g, phi, t) in zip(k.gates, fluxes, (0.0, 16.0))
            gate!(step!(s, :q3, t, t + 12.0, phi), g, t, t + 12.0)
        end
        modulate!(s, :q3, t -> 32 <= t < 56 ? k.rs["flux_amp"] * sin(2pi * k.rs["freq"] * (t - 32)) : 0.0)
        gate!(s, :q3_r3, 0.0, 62.0)                             # only so that the solver stops at the end
        m = time_model(dev, k.c.op, k.c.spec, s, 0:0.5:62; dissipation = true)
        append!(m.stops, [32.0, 56.0])
        for levels in ((:q1 => 1, :q5 => 1), (:q5 => 1,))
            slow = evolve(m, Dict{Symbol,Int}(levels...), 0:0.5:62; observables = number_operators(m.sys)).expect[:, end]
            @test C.follow(sys, S, C.start(sys, levels), 1)[:, 2] ≈ slow atol = 2e-4
        end

        r = result(C.run_case(copy_case("trotter_chain", "example", "steps  = 50" => "steps  = 30", "[23, 50]" => "[20, 30]")))
        @test r["left_relay"][1] < 0.01                         # the tone of the example empties the relay
        # one way, the sink alone keeps cos^2 of its angle and what T1 leaves; an amplitude m left in the relay moves that by 2 m sin^2
        @test r["sink_keep"][1] ≈ cos(0.30)^2 * exp(-0.272 / 25) atol = 2 * sqrt(r["left_relay"][1]) * sin(0.30)^2
        @test abs(complex(r["loop_re"][1], r["loop_im"][1])) < 0.1
        # a tone 0.4 MHz off leaves an amplitude in the relay, and the sink then feeds the source
        off = result(C.run_case(copy_case("trotter_chain", "example", "steps  = 50" => "steps  = 30", "[23, 50]" => "[20, 30]", "0.36257" => "0.36217")))
        @test off["left_relay"][1] > 0.03 && off["source_from_sink"][1] > 10 * r["source_from_sink"][1]
        @test abs(complex(off["loop_re"][1], off["loop_im"][1])) ≈ sqrt(off["left_relay"][1]) rtol = 0.3

        bad(a, b) = errmsg(() -> C.read_case(copy_case("trotter_chain", "example", a => b)))
        @test occursin("is not a coupling between", bad("first     = \"q1_q3\"", "first     = \"q3_q5\""))
        @test occursin("r3 is a", bad("relay     = \"q3\"", "relay     = \"r3\"")) || occursin("must differ", bad("relay     = \"q3\"", "relay     = \"r3\""))
        @test occursin("parameter must be one of", bad("[run]", "[[sweep]]\nparameter = \"reset.width\"\nvalues = [1]\n\n[run]"))
        @test occursin("window", bad("[23, 50]", "[23, 51]"))
        @test occursin("at least 25", bad("steps  = 50", "steps  = 20"))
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
    @testset "cz_gate in random circuits" begin
        Z = CZGate
        g = Z.group()
        # the numbers of SCQO's _clifford2q, which has the same gate set and the same rule for the shortest decomposition
        @test length(g.layers) == 11520 && sum(count(==(Z.CZ), l) for l in g.layers) / 11520 == 1.5
        @test sum(count(!=(Z.CZ), l) for l in g.layers) / 11520 ≈ 3.1219618 atol = 1e-7
        depths = [1, 2, 4, 6, 8, 12, 16, 24, 32]
        circuits = Z.random_circuits(depths, 40)
        product(ls) = foldl((U, l) -> Z.unitary(l) * U, ls; init = Matrix{ComplexF64}(I, 4, 4))
        @test all(abs(product(l)[1, 1]) ≈ 1 for c in circuits for l in c)
        @test circuits[1] == Z.random_circuits(depths, 1)[1] != Z.random_circuits(depths, 1; seed = 2)[1]

        still = (; slot = 48.0, kept = 1.0, gap = [0.0], change = zeros(3, 1), left_q = [0.0], left_c = [0.0], shift = (x, y) -> zeros(3), settle = 0.0, slope = 0.0, zz = 0.0)
        N = Z.NOTHING_ELSE
        epc(gate, x; kw...) = Z.budget(gate, (; pulse = 28.0, suffers = merge(N, x), depths, sequences = 40, draws = 4, seed = 1, kw...); circuits)
        @test epc(still, (;)).epc ≈ 0 atol = 1e-6
        # T1 and T2: the average error of two idling qubits, to first order
        t1, t2 = (30e3, 40e3), (20e3, 30e3)
        b = epc(still, (; t1, t2))
        @test b.epc ≈ b.clifford * sum(1 ./ (5 .* t1) .+ 2 ./ (5 .* t2)) rtol = 0.03
        @test b.epc == b.floor
        @test b.alone[1] + b.alone[2] ≈ b.epc rtol = 0.02
        # |11> lost: a quarter of it for each gate; pulses: 6/5 of a single-qubit error for each pulse played
        @test epc(merge(still, (; kept = 0.99)), (; loss = true)).epc ≈ b.gates * 0.01 / 4 rtol = 0.03
        played(m) = sum(count(l -> l != Z.CZ && l[m] != 0, c[end]) for c in circuits) / (40 * 33)
        @test epc(still, (; excess = (2e-3, 1e-3))).epc ≈ 1.2 * (2e-3 * played(1) + 1e-3 * played(2)) rtol = 0.03
        # a phase that only a gate close behind another gets: the virtual Z takes the mean of it, the rest stays
        near = merge(still, (; left_q = zeros(3), left_c = zeros(3), gap = [0.0, 30.0, 31.0], change = [0.0 0.0 0.0; 0.4 0.4 0.0; 0.4 0.4 0.0]))
        b = epc(near, (; lines = true))
        @test b.vz[1] < -0.05 && abs(b.vz[2]) < 0.03 && b.epc_isolated > 1.2 * b.epc > 0
        # noise in a Ramsey of the moving member, three pulses long: echo decay and slow decay in closed form
        ramsey = [[[(1, 0), (0, 5), (0, 5), (2, 0)]]]
        clocks = [[Z.clocked(still, l, 200.0) for l in c] for c in ramsey]
        left(x; draws = 1) = Z.survival(still, ramsey, clocks, merge(N, x), (0.0, 0.0); pulse = 200.0, draws, seed = 1)[1]
        @test left((; t2 = (3000.0, Inf))) ≈ (1 + exp(-600 / 3000)) / 2 rtol = 1e-9
        @test left((; slow = (1 / 900, 0.0)); draws = 4000) ≈ (1 + exp(-(600 / 900)^2)) / 2 rtol = 0.01
        @test Z.limit(28.0, 30e3, 20e3) ≈ 28 / 180e3 + 28 / 60e3 rtol = 2e-3
        @test [Z.percent(x) for x in (0.02, 0.0304, -0.0012, -1e-6)] == ["2.00", "3.04", "-0.12", "0.00"]

        # the phases that are added up gate by gate are those of the whole string of pulses played at once, off the apex too
        dir = copy_case("cz_gate", "example_circuits", "q1_z = 0.0" => "q1_z = 0.06", "q1 = 5.18" => "")
        k = Z.read_case(dir)
        dev = k.c.device
        idle = Z.pulsed(k, dev, 0.0, 0.0)
        q, c = 0.0907, -0.2093
        h = Z.in_circuits(k, dev, idle, q, c)
        layers = [Z.CZ, (0, 1), Z.CZ, Z.CZ, (0, 1), (0, 1), (0, 1), Z.CZ, (0, 1), (0, 1)]
        clock = Z.clocked(h, layers, 30.0)
        begins = [sum(clock.time[1:n-1]) for n in eachindex(layers) if layers[n] == Z.CZ]
        string_ = Z.play(k, dev, idle, reduce(vcat, [Z.gate_pulses(k, q; start = t) for t in begins]),
                         reduce(vcat, [Z.coupler_pulses(k, c; start = t) for t in begins]), Z.opens(k), sum(clock.time))
        alone = Z.one_gate(k, dev, idle, q, c)
        apart(a) = a[2:3] .- a[1]
        added = vec(sum(clock.phase; dims = 2))
        @test abs(added[2]) > 0.5                                       # off its apex the idle member is turned as well
        @test abs.(Z.turn.(apart(string_.angle) .- length(begins) .* apart(alone.angle) .- added[1:2])) ≈ [0, 0] atol = 0.04

        run = copy_case("cz_gate", "example_circuits", "points  = 9" => "points = 7", "# measured  = [0.021, 0.001]" => "measured = [0.05, 0.001]")
        r = result(Z.run_case(run))
        @test r["circuit_floor"] < r["circuit_epc"][1] < r["circuit_epc_isolated_z"] && r["circuit_measured"] == [0.05, 0.001]
        @test all(r["circuit_without"] .< r["circuit_epc"][1] + 1e-4) && Set(r["circuit_cause"]) == Set(["t1", "t2", "slow", "flux", "lines", "loss", "excess", "zz"])
        @test r["scan_epc"][1, 1] == r["scan_epc"][2, 1] ≈ r["circuit_epc"][1]
        @test minimum(r["scan_epc"][:, 2]) < 0.7 * r["scan_epc"][1, 1]
        bad(p...) = errmsg(() -> Z.read_case(copy_case("cz_gate", "example_circuits", p...)))
        @test occursin("longer than 2 t1", bad("t2          = { q1 = 20000" => "t2          = { q1 = 70000"))
        @test occursin("missing q2", bad("t1          = { q1 = 30000, q2 = 40000 }" => "t1 = { q1 = 30000 }"))
        @test occursin("t2star", bad("t2star      = { q1 = 8000" => "t2star      = { q1 = 28000"))
        @test occursin("share", bad("# measured  = [0.021, 0.001]" => "measured = 2.1"))
        @test occursin("unknown key", bad("# t1_gate " => "t1_gates "))
    end
    @testset "idle_points" begin
        I_ = IdlePoints
        P, a = I_.Pulse(24.0, 0.6), -0.18
        E(f) = [0.0, f, 2f + a, 3f + 3.3a]
        up = [1.0, sqrt(2), sqrt(3)]
        # its own pulse alone: a pi, all of it; and the frame it is written in
        U = I_.kick(E(4.8), up, P, 0.0, P, 4.8, a; angles = (pi, 0.0), dt = 0.1)
        @test abs2(U[2, 1]) > 0.999 && norm(U'U - I) < 1e-6
        # a weak drive, the qubit at rest: its angle times the pulse's spectrum there, in closed form
        idle = I_.Pulse(24.0, 0.0)
        share(x) = sinc(x) / (1 - x^2)
        for (line, el) in ((1, 1.0), (2, sqrt(2))), det in (0.0, 0.03, -0.048)
            fd = (line == 1 ? 4.8 : 4.8 + a) - det
            U = I_.kick(E(4.8), up, idle, 1e-3, P, fd, a; angles = (0.0, pi), dt = 0.1)
            @test abs(U[line+1, line]) ≈ 1e-3 * el * pi / 2 * abs(share(24det) * (1 - 0.6det / a)) rtol = 0.01
        end
        x, y = (I_.disturbance(E(4.8), up, P, 0.15, P, 4.8 - 0.048, a; dt, phases) for (dt, phases) in ((0.5, 6), (0.1, 16)))
        @test x.error ≈ y.error rtol = 0.05
        @test I_.disturbance(E(4.8), up, P, 0.0, P, 4.8, a).error == 0
        # the qubit's own pulse brings a neighbour nearer: more than the kick at rest does
        rest = I_.lost(I_.kick(E(4.8), up, idle, 0.15, P, 4.752, a; angles = (0.0, pi / 2)), Matrix(1.0I, 4, 4)).error
        @test x.error > 1.2 * (1 + 3 * 8 / 44) * rest

        dir = copy_case("idle_points", "example")
        r = result(I_.run_case(dir))
        k = I_.read_case(dir)
        dev = k.c.device
        @test [k.here[e] for e in (:q1, :q2)] ≈ [5.18, 4.67] atol = 1e-9            # [anchor], each qubit alone
        @test r["set"][1] == "now" && r["f01"][:, 1] ≈ [5.18, 4.67] && issorted(r["total"][2:end])
        @test all(f -> !(4.635 <= f <= 4.645), r["f01"][2, 2:end]) && isnan(r["held_q2_total"][5])            # [avoid]
        # the volts put every qubit where the set says
        for s in 1:size(r["bias"], 2)
            op = OpPoint(merge(k.c.op.settings, Dict{Symbol,Any}(Symbol(l) => v for (l, v) in zip(r["lines"], r["bias"][:, s]))))
            @test [I_.own_f01(dev, op, k.c.spec, e) for e in (:q1, :q2)] ≈ r["f01"][:, s] atol = 1e-6
        end
        # the CZ stands where the moving member's 1-2 line is the other's 0-1
        g = I_.parked(k, :q1, r["gate_f01"][1, 1])
        @test g.E[3] - g.E[2] ≈ 4.67 atol = 1e-6
        # ZZ: the pair in one model, moved onto its frequencies
        m = ModelSpec(q1 = Charge(10, 4), q2 = Charge(10, 4), c = Charge(10, 3))
        at_ = OpPoint(q1_z = 0.0, c_z = 0.26)
        @test predict(first(anchor(dev, at_, m, Dict(:q1 => 5.18, :q2 => 4.67))), :zz, [:q1, :q2], at_, m) ≈ r["zz"][1, 1] rtol = 1e-4
        @test abs(r["zz"][1, 2]) <= abs(r["zz"][1, 1]) + 1e-9                        # the best of the biases
        # the search finds what trying every set finds
        T = I_.tables(k)
        @test first(I_.ranked(k, T)[1]) == first(I_.ranked(k, T; limit = 0)[1])

        never = copy_case("idle_points", "example", "q2 = { min = 4.60, max = 4.67, length = 8 }" => "q1 = [4.70, 4.75]\nq2 = [4.67]")
        @test result(I_.run_case(never))["sets_usable"] == 0                         # q1 below the resonance: no CZ
        bad(p...) = errmsg(() -> I_.read_case(copy_case("idle_points", "example", p...)))
        @test occursin("cannot reach", bad("max = 4.67" => "max = 4.80"))
        @test occursin("three levels", bad("q2 = \"Charge(10, 4)\"" => "q2 = \"Charge(10, 2)\""))
        @test occursin("missing default", bad("default = 0.1" => "#"))
        @test occursin("two_in", bad("other  = \"q2\"" => "other = \"q1\""))
    end
    @testset "idle_points against a chip" begin
        # CrossV1, 2026-12-12: q4 idled 12 MHz from q3 and both suffered. A day of benchmarks at four places ended at 4.518 GHz.
        # Frequencies, pulses and crosstalk as measured there; the study has not seen the benchmarks.
        root = mktempdir()
        qubits = ((:q1, 4.38672, -0.1802, 0.757), (:q2, 4.29669, -0.1802, 0.363), (:q3, 4.62798, -0.1764, 0.757), (:q4, 4.640, -0.1754, 0.633), (:q5, 4.24834, -0.1788, 0.455))
        open(joinpath(mkpath(joinpath(root, "twin")), "design.toml"), "w") do io
            println(io, "[chip]\nname = \"CrossV1\"")
            for (q, f, a, _) in qubits
                Ec, Ej = transmon_from(f, a)
                println(io, "[elements.$q]\ntype = \"tunable_transmon\"\nEc = $Ec\nEj_max = $Ej\nd = 0.0\nflux_offset = 0.0\nng = 0.0\n[controls.$(q)_z]\ntype = \"flux_line\"\nM = { $q = 1.17 }")
            end
        end
        open(joinpath(root, "task.toml"), "w") do io
            println(io, "[twin]\npath = \"twin\"\nversion = \"design\"\n[model]")
            foreach(q -> println(io, q[1], " = \"Charge(12, 4)\""), qubits)
            println(io, "[qubits]")
            foreach(q -> println(io, q[1], " = { length = 32, drag = $(q[4]) }"), qubits)
            println(io, "[candidates]\nq4 = [4.46, 4.49, 4.518, 4.55, 4.592, 4.62, 4.64]\n[crosstalk]\ndefault = 0.0\n\"q2>q5\" = 0.188\n\"q5>q2\" = 0.143\n\"q5>q1\" = 0.055\n",
                    "\"q2>q4\" = 0.039\n\"q1>q4\" = 0.077\n\"q3>q4\" = 0.16\n\"q4>q3\" = 0.095\n\"q1>q3\" = 0.112")
        end
        r = result(IdlePoints.run_case(root))
        y = Dict(zip(r["held_q4_f01"], r["held_q4_total"]))
        @test argmin(y) == 4.518
        @test y[4.64] > y[4.592] > 2 * y[4.518]
        # 1.83 pulses a Clifford; measured 0.18 to 0.28 % on q2, 0.23 to 0.28 % on q5, 0.29 % on q3 with q4 at 4.592 GHz
        i = findfirst(==("q2"), r["qubits"]), findfirst(==("q5"), r["qubits"])
        @test all(e -> 0.15 < 183.3e < 0.3, (r["error"][i[1], 1], r["error"][i[2], 1]))
    end
    @testset "a flux line from its measurements" begin
        Z = CZGate
        true_ = [(-0.20, 1.5), (-0.05, 14.0), (-0.02, 130.0)]
        t = collect(0.5:1.0:300)
        f = Z.step_tails(t, 1.01 .* [Z.response(true_, x) for x in t])
        @test f.scale ≈ 1.01 rtol = 1e-4
        @test [x[1] for x in f.tails] ≈ [x[1] for x in true_] rtol = 0.01
        @test [x[2] for x in f.tails] ≈ [x[2] for x in true_] rtol = 0.01
        # a filter that knows the line leaves nothing; any other leaves H_line / H_filter, at every s
        H(tails, s) = 1 + sum(A * s * u / (1 + s * u) for (A, u) in tails; init = 0.0)
        @test isempty(Z.behind([(-0.05, 14.0)], [(-0.05, 14.0)])) && isempty(Z.behind(true_, true_; together = true))
        filt = [(-0.0315, 53.8), (0.01, 300.0)]
        for s in (1e-4, 3e-3, 0.05, 1.0)
            @test H(Z.behind(true_, filt), s) ≈ H(true_, s) / (H(filt[1:1], s) * H(filt[2:2], s)) rtol = 1e-9
            @test H(Z.behind(true_, filt; together = true), s) ≈ H(true_, s) / H(filt, s) rtol = 1e-9
        end
        run = mktempdir()
        dir = mkpath(joinpath(run, "analysis", "q2"))
        h5open(joinpath(dir, "ramsey_cryoscope_plotdata.nc"), "w") do h
            h["duration"], h["step_response"] = collect(1e-9 .* (1:300)), [Z.response(true_, x - 0.5) for x in 1:300]
        end
        write(joinpath(run, "result.json"), """{"fit": {"q2": {"tail_amp_1": 0.0993, "tail_tau_1_ns": 870.0, "tail_amp_2": null, "tail_tau_2_ns": null}}}""")
        write(joinpath(run, "parameters.json"), """{"pulse_len_ns": 4000}""")
        t2, y2, target = Z.read_step(run)
        @test target == "q2" && t2 ≈ t
        @test Z.step_tails(t2, y2).tails[2][2] ≈ 14.0 rtol = 0.01
        (A, u), = Z.read_tail(run)
        # what this tail leaves behind the 4 us pulse is what was read
        @test Z.arrives(Z.Line(0.0, [(A, u)]), [Z.Pulse1(1.0, 0.0, 4000.0, 0.0)], [4000.2]; dt = 0.5)[1] ≈ 0.0993 rtol = 0.01
        @test occursin("say which target", errmsg(() -> Z.read_step(run; target = "q7")))
    end
    @testset "readout_pulse_shaping" begin
        r = result(ReadoutPulse.run_case(copy_case("readout_pulse_shaping", "example", "dt        = 0.5" => "dt = 1.0")))
        @test maximum(r["field_re"][1, :] .^ 2 .+ r["field_im"][1, :] .^ 2) ≈ 2218.55 rtol = 1e-5    # SCQ.jl 712a1b3
    end
    @testset "readout_neighbours" begin
        N = ReadoutNeighbours
        # the coherence of the qubit against a master equation of qubit, resonator and filter
        function master(r, tone, b, shape, stop, dims)
            on(i, x) = tensor((j == i ? x : qeye(d) for (j, d) in enumerate(dims))...)
            a, w = on(2, destroy(dims[2])), 2pi
            H0 = w * ((r.f0 - tone) * on(1, projection(2, 0, 0)) + (r.f1 - tone) * on(1, projection(2, 1, 1))) * a' * a
            out, width = a, r.kappa
            if r.filter !== nothing
                out, p = on(3, destroy(dims[3])), r.filter
                H0 += w * (p.freq - tone) * out' * out + w * p.j * (a' * out + a * out')
                width = p.kappa
            end
            g = sqrt(w * width)
            H = QobjEvo((H0, (im * (out' - out), (p, t) -> g * b * N.height(shape, t))))
            psi = tensor((basis(2, 0) + basis(2, 1)) / sqrt(2), (basis(d, 0) for d in dims[2:end])...)
            s = on(1, basis(2, 1) * basis(2, 0)')
            return 2mesolve(H, psi, [0, stop], [g * out]; e_ops = [s], progress_bar = Val(false), reltol = 1e-8, abstol = 1e-10, tstops = collect(0:1.0:stop)).expect[1, end]
        end
        shape = N.Shape(length = 40.0, edge = 2.0, ringup = 8.0, ringup_ratio = 0.5)
        p = (freq = 6.015, kappa = 0.03, j = 0.008)
        for (r, b, dims) in ((N.Resonator(6.03, 6.026, 0.004, 0.0, nothing), 0.8, (2, 9)), (N.Resonator(6.03, 6.026, N.resonance(6.03, p)[2], 0.0, p), 0.35, (2, 5, 9)))
            d = N.disturb(r, 6.0, b, shape; stop = 100.0)
            @test abs(d.coherence - master(r, 6.0, b, shape, 100.0, dims)) < 5e-4
            @test abs(d.coherence) < 0.99
        end

        # a resonator seen at f behind its filter; a filter much wider than everything is a line width of 4 j^2 / kappa
        x = N.behind_filter(6.03, p)
        @test N.resonance(x, p)[1] ≈ 6.03 atol = 1e-10
        wide = (freq = 6.03, kappa = 1.0, j = 0.03)
        @test N.resonance(6.03, wide)[2] ≈ 4 * 0.03^2 rtol = 0.01
        one_, two = N.Resonator(6.03, 6.029, 0.0036, 0.0, nothing), N.Resonator(6.03, 6.029, 0.0036, 0.0, wide)
        plain = N.Shape(length = 280.0, edge = 1.0)
        flip(r, b, s; kw...) = N.flipped(N.disturb(r, 5.94, b, s; stop = 580.0, kw...))
        @test flip(one_, 1.0, plain) ≈ flip(two, 1.0, plain) rtol = 0.1

        # photons: the steady field of a tone, in closed form
        b = N.wave(one_, 6.03, 50.0)
        @test 4b^2 / (2pi * 0.0036) ≈ 50
        @test N.disturb(one_, 6.03, b, N.Shape(length = 2000.0); stop = 1990.0).left ≈ 50 rtol = 1e-3
        # a flip grows as the power, and the two halves of an edge cancel 1/(2 d) apart
        @test flip(one_, sqrt(2), plain) ≈ 2flip(one_, 1.0, plain) rtol = 0.02
        step(t) = N.Shape(length = 280.0, edge = 1.0, ringup = t, ringdown = t, ringup_ratio = 0.5, ringdown_ratio = 0.5)
        @test flip(one_, 1.0, step(1 / 0.18)) < 0.02 * flip(one_, 1.0, plain)
        @test flip(one_, 1.0, step(2 / 0.18)) > 0.8 * flip(one_, 1.0, plain)
        @test N.cancelling(-0.09, 20.0) ≈ [0.5 / 0.09, 1.5 / 0.09]
        # x180s in the middle of the pulse and half a window later take the phase back, not the flips
        d, e = (N.disturb(one_, 5.94, 2.0, plain; stop = 580.0, flips) for flips in ((), (140.0, 430.0)))
        @test abs(angle(d.coherence)) > max(0.1, 50 * abs(angle(e.coherence)))
        @test N.flipped(e) ≈ N.flipped(d) rtol = 0.2
        @test N.height(step(16.0), 8.0) == N.height(step(16.0), 272.0) == 0.5 && N.height(step(16.0), 100.0) == 1 && N.height(step(16.0), 280.0) == 0

        dir = copy_case("readout_neighbours", "example")
        r = result(N.run_case(dir))
        @test r["neighbour"] == ["q2", "q3"] && r["photons"] ≈ 50
        @test r["flip_x180"][1] > 10 * minimum(maximum(r["scan_flip"]; dims = 1)) && r["wave"][2] == 1
        # with a calibration of both, the wave at r2: 80 photons at -33 dBm there, 100 at -30 dBm at r1
        k = N.read_case(dir)
        r1, r2 = N.resonator_of(k.c, :q1, :r1), N.resonator_of(k.c, :q2, :r2)
        @test r["wave"][1] ≈ (N.wave(r2[1], 6.1946, 80.0)^2 / 10^-3.3) / (N.wave(r1[1], 6.1043, 100.0)^2 / 10^-3)
        # the same by power: 3 dB more than the calibration
        r = result(N.run_case(copy_case("readout_neighbours", "example", "photons   = 50 " => "dbm = -26.9897\nfreq = 6.1043 ")))
        @test r["photons"] ≈ 200 rtol = 1e-4
        bad(p...) = errmsg(() -> N.read_case(copy_case("readout_neighbours", "example", p...)))
        @test occursin("either photons or dbm", bad("photons   = 50 " => "photons = 50\ndbm = -30 "))
        @test occursin("needs [field.r1] calibration", bad("photons   = 50 " => "dbm = -30 ", "[field.r1] " => "[field.r3] "))
        @test occursin("twice", bad("q3 = \"r3\"" => "q3 = \"r1\"", ))
        @test occursin("do not use", bad("[field.r2]" => "[field.r9]"))
        @test occursin("do not fit", bad("length = 280" => "length = 1"))
        both_ = copy_case("readout_neighbours", "example", "chi         = 1.0e-3" => "kappa = 0.004\nchi = 1.0e-3")
        @test occursin("kappa or filter", errmsg(() -> N.run_case(both_)))
    end
    @testset "readout_limit" begin
        L = ReadoutLimit
        dir = copy_case("readout_limit", "example")
        k = L.read_case(dir)
        f, own = 6.10428, L.resonator_of(k.c, :q1, :r1)[1]
        # the field of a square pulse is the closed one of SCQ.Fields
        a = L.filling(own, 1, f, 1.0, L.Shape(length = 200.0, edge = 0.0); stop = 300.0, dt = 0.5)
        b = pulsed_field(own.f1 - f, own.kappa, 1.0, Pulse(:square; Du = 200.0))[1]
        @test abs.(a[[100, 400, 550]]) ./ abs(a[400]) ≈ abs.(b.([50.0, 200.0, 275.0])) ./ abs(b(200.0)) rtol = 1e-6

        # the qubit after a pulse against the Schrodinger equation in the lab frame, where the readout throws it out of 1
        sys = L.qubit_at(k, 0.4)
        X, n = sys.locals[:q1].Q, 100.0
        A = 0.15 .* abs.(L.filling(own, 1, f, L.wave(own, f, n), L.Shape(length = 100.0); stop = 160.0, dt = 1 / f))
        P = L.played(L.propagators(sys, X, f, maximum(A), 0.01), 0.01, A, 1)
        N = length(A)
        H = QobjEvo((Qobj(sys.H0), (Qobj(ComplexF64.(X)), (p, t) -> 2pi * A[clamp(floor(Int, t * f) + 1, 1, N)] * cos(2pi * f * t))))
        psi = zeros(ComplexF64, size(X, 1))
        psi[2] = 1
        r = sesolve(H, Qobj(psi), [0, N / f]; progress_bar = Val(false), maxiters = 10^8, reltol = 1e-9, abstol = 1e-11, tstops = collect(1:N-1) ./ f).states[end].data
        @test P ≈ abs2.(r) atol = 1e-4
        @test sum(P) ≈ 1 && 0.01 < 1 - P[2]

        # a weak drive: the Stark shift of second-order perturbation theory
        E = sys.locals[:q1].E
        moved(i, a) = sum(abs2(X[i, j]) * (a / 2)^2 * (1 / (E[i] - E[j] - f) + 1 / (E[i] - E[j] + f)) for j in eachindex(E) if j != i)
        @test L.amplitude_of_shift(sys, X, f, abs(moved(2, 0.1) - moved(1, 0.1)); step = 0.01, top = 0.3) ≈ 0.1 rtol = 0.02
        @test occursin("no drive", errmsg(() -> L.amplitude_of_shift(sys, X, f, 0.5; step = 0.05, top = 0.2)))

        @test L.safe_up_to([1.0, 2.0, 3.0], [0.0, 0.02, 0.0], 0.01) == (1.0, 1)           # a safe power above a bad one does not count
        @test L.safe_up_to([1.0, 2.0], [0.02, 0.0], 0.01) == (0.0, 0) && L.safe_up_to([1.0, 2.0], [0.0, 0.01], 0.01) == (2.0, 2)

        few = "photons = { min = 20, max = 220, length = 21 }" => "photons = [40, 80, 120, 160]"
        charge = "ng = { min = 0.0, max = 0.5, length = 11 }" => "ng = [0.4, -0.4, 0.6, 0.1]"
        r = result(L.run_case(copy_case("readout_limit", "example", few, charge, "# freq    = 6.1043" => "freq = 6.1043")))
        @test r["lost"][:, 1, :] ≈ r["lost"][:, 2, :] atol = 1e-3                                 # ng and -ng, and one period on
        @test r["lost"][:, 1, :] ≈ r["lost"][:, 3, :] atol = 1e-3
        @test r["limit"][1] == 160 && r["limit"][2] <= r["limit_average"][2] < 160 && r["first_to_1"] > 1
        @test all(r["average"] .<= r["worst"] .+ 1e-12) && dropdims(sum(r["population"]; dims = 1); dims = 1) ≈ ones(4, 4, 2)
        @test r["limit_dbm"][2] ≈ -30 + 10log10(r["limit_average"][2] / 60) atol = 1e-6
        # twice the shift at the same photons is a stronger drive
        weak, strong = (result(L.run_case(copy_case("readout_limit", "example", few, charge, "# stark  = { photons = 60, shift = 0.080 }" => "stark = { photons = 60, shift = $x }")))["drive"] for x in (0.04, 0.08))
        @test 1.3 < strong / weak < 1.6
        bad(p...) = errmsg(() -> L.read_case(copy_case("readout_limit", "example", p...)))
        @test occursin("must be Charge", bad("q1 = \"Charge(16, 12)\"" => "q1 = \"Duffing(5)\""))
        @test occursin("rising", bad(few[1] => "photons = [40, 20]"))
        @test occursin("this study reads r1 only", bad("[field.r1]" => "[field.r2]"))
        @test occursin("missing shift", bad("# stark  = { photons = 60, shift = 0.080 }" => "stark = { photons = 60 }"))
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
