using SCQ.Importers, SCQ.Models, SCQ.Observables, SCQ.Inference
using HDF5, JSON

@testset "Importers" begin
    NAMES = """
    device = "CHIP"
    [elements]
    Q1 = "q1"
    [resonators]
    Q1 = "r1"
    [couplers]
    Q1_Q2 = "c1"
    [flux_lines]
    q1_z = ["z1", "Q1"]
    c1_z = ["zc"]
    """
    function import_twin(names = NAMES)
        dir = fixture_twin()
        names === nothing || write(joinpath(dir, "scqo.toml"), names)
        return open_twin(dir)
    end

    "A run folder as SCQO writes it, with one estimator output. Python writes the plot data as netCDF4 = HDF5."
    function fake_run(experiment, estimator, meta; target = "Q1", params = Dict(), fit = Dict(),
                      record = Dict(), plotdata = nothing,
                      snapshot = Dict("z1" => Dict("idle_flux" => 0.1), "zc" => Dict("idle_flux" => -0.05)))
        dir = joinpath(mktempdir(), "run")
        out = mkpath(joinpath(dir, "analysis", target))
        put(name, x) = write(joinpath(dir, name), JSON.json(x))
        put("record.json", merge(Dict("run_id" => "20261201-000000-001-CHIP-$experiment-01",
            "experiment" => experiment, "device" => "CHIP", "cooldown" => "cd7", "targets" => [target],
            "outcomes" => Dict(target => "successful"), "started_at" => "2026-12-01T00:00:00+08:00",
            "versions" => Dict("scqat" => "0.38.0")), record))
        put("parameters.json", params)
        put("result.json", Dict("fit" => Dict(target => fit)))
        put("device_before.json", snapshot)
        write(joinpath(out, estimator * "_metadata.json"), JSON.json(merge(Dict("estimator_name" => estimator), meta)))
        plotdata === nothing || h5open(joinpath(out, estimator * "_plotdata.nc"), "w") do f
            for (k, v) in plotdata
                f[k] = v
            end
        end
        return dir
    end
    reason(imp) = only(imp.skipped).reason
    t1(; kw...) = fake_run("qubit_relaxation", "qubit_relaxation",
                           Dict("t1" => 3.3e-5, "t1_stderr" => 1.2e-6, "success" => true); kw...)

    @testset "names" begin
        bad(text) = errmsg(() -> read_names(import_twin(text)))
        @test read_names(import_twin()).flux_lines[:q1_z] == ["z1", "Q1"]
        @test occursin("scqo.toml is missing", bad(nothing))
        @test occursin("would be read as 0 V", bad(replace(NAMES, "c1_z = [\"zc\"]" => "")))
        @test occursin("not an element", bad(replace(NAMES, "Q1 = \"q1\"" => "Q1 = \"q9\"")))
        @test occursin("expected resonator", bad(replace(NAMES, "Q1 = \"r1\"" => "Q1 = \"q1\"")))
        @test occursin("two flux lines", bad(replace(NAMES, "[\"zc\"]" => "[\"z1\"]")))
        @test occursin("unknown key", bad("foo = 1\n" * NAMES))
    end

    @testset "a scalar, written and read back" begin
        tw = import_twin()
        imp = read_run(tw, t1())
        @test isempty(filter(r -> r.observable == :T1, records(tw)))   # nothing written yet
        path = only(import_records!(tw, imp))
        r = only(records(tw; observable = :T1))
        @test r.value ≈ 33_000 && r.sigma ≈ 1200                       # s -> ns
        @test r.target == [:q1] && r.cooldown == "cd7"
        @test r.at == OpPoint(; q1_z = 0.1, c1_z = -0.05)               # every line, at idle
        @test r.source["scqat"] == "0.38.0" && r.source["experiment"] == "qubit_relaxation"
        @test only(r.source["inputs"])["path"] == "analysis/Q1/qubit_relaxation_metadata.json"
        @test basename(path) == "20261201-000000-001-CHIP-qubit_relaxation-01_qubit_relaxation.toml"
        @test occursin("imported already", errmsg(() -> import_records!(tw, imp)))
        @test occursin("T1 q1: 33000.0", sprint(show, MIME"text/plain"(), imp))
    end

    @testset "a run that cannot be placed is refused" begin
        tw = import_twin()
        @test occursin("a run of OTHER", errmsg(() -> read_run(tw, t1(; record = Dict("device" => "OTHER")))))
        @test occursin("no cooldown", errmsg(() -> read_run(tw, t1(; record = Dict("cooldown" => "")))))
        @test occursin("no idle bias for flux line c1_z",
                       errmsg(() -> read_run(tw, t1(; snapshot = Dict("z1" => Dict("idle_flux" => 0.1))))))
        two = Dict("z1" => Dict("idle_flux" => 0.1), "Q1" => Dict("idle_flux_v" => 0.2), "zc" => Dict("idle_flux" => 0.0))
        @test occursin("several idle biases", errmsg(() -> read_run(tw, t1(; snapshot = two))))
        @test occursin("not a run folder", errmsg(() -> read_run(tw, mktempdir())))
    end

    @testset "what is not imported is listed with its reason" begin
        tw = import_twin()
        imp = read_run(tw, t1(; record = Dict("outcomes" => Dict("Q1" => "failed"))))
        @test occursin("is failed", reason(imp)) && isempty(imp.files)
        @test occursin("nothing to import", errmsg(() -> import_records!(tw, imp)))
        @test occursin("no element for Q5", reason(read_run(tw, t1(; target = "Q5"))))
        @test occursin("no importer", reason(read_run(tw, fake_run("x", "cryoscope", Dict()))))
        imp = read_run(tw, fake_run("qubit_relaxation", "qubit_relaxation",
                                    Dict("t1" => 3e-5, "t1_stderr" => 1e-6, "success" => false)))
        @test occursin("no success", reason(imp))
    end

    @testset "sigma" begin
        tw = import_twin()
        run = fake_run("readout_frequency", "readout_freq_fidelity",
            Dict("dip_fit_success" => true, "chi" => 3.3e6, "full_freq_dress0" => 7.1e9, "fwhm_dress0" => 2e6))
        imp = read_run(tw, run)
        @test isempty(imp.files) && length(imp.skipped) == 3
        @test all(s -> occursin("assign one", s.reason), imp.skipped)
        imp = read_run(tw, run; sigma = Dict("chi" => 5e-5))
        r = only(filter_records(imp))
        @test r.observable == :chi && r.target == [:q1, :r1] && r.value ≈ 3.3e-3 && r.sigma == 5e-5
        @test only(imp.files)[2]["assigned_sigma"] == Dict("chi" => 5e-5)
        import_records!(tw, imp)
        @test only(records(tw; observable = :chi)).source["assigned_sigma"]["chi"] == 5e-5
        # an assigned sigma never replaces one that scqat gives
        imp = read_run(tw, t1(); sigma = Dict("T1" => 1.0))
        @test only(filter_records(imp)).sigma ≈ 1200
        @test !haskey(only(imp.files)[2], "assigned_sigma")
        @test occursin("unknown observable", errmsg(() -> read_run(tw, run; sigma = Dict("Chi" => 1))))
        @test occursin("> 0", errmsg(() -> read_run(tw, run; sigma = Dict("chi" => 0))))
    end

    @testset "lines: qubit, ladder, resonator, coupler, Ramsey" begin
        tw = import_twin()
        peak(f) = Dict("full_freq" => f, "detuning_err" => 1e5)
        spec(peaks; fit = Dict()) = read_run(tw, fake_run("qubit_spectroscopy", "qubit_spectroscopy", Dict("peaks" => peaks); fit))
        r = only(filter_records(spec([peak(4.9e9)])))
        @test r.observable == :f01 && r.value ≈ 4.9 && r.sigma ≈ 1e-4
        @test occursin("does not say which", reason(spec([peak(4.9e9), peak(4.8e9)])))
        @test only(filter_records(spec([peak(4.9e9), peak(4.8e9)]; fit = Dict("f_01_hz" => 4.8e9)))).value ≈ 4.8
        @test occursin("no peak", reason(spec([])))

        ladder(; kw...) = read_run(tw, fake_run("qubit_spectroscopy_ladder", "qubit_spectroscopy_ladder",
            merge(Dict("success" => true, "level" => 2, "line_full_freq" => 4.7e9, "line_detuning" => -200e6,
                       "doublet" => false, "chosen_peak" => 1, "peaks" => [peak(1.0), peak(4.7e9)]), Dict(String(k) => v for (k, v) in kw))))
        r = only(filter_records(ladder()))
        @test r.observable == :f12 && r.value ≈ 4.7 && r.sigma ≈ 1e-4
        # a charge-parity doublet is placed at its centre
        @test only(filter_records(ladder(; doublet = true, doublet_centre = -199.5e6))).value ≈ 4.7005
        @test occursin("not the 1-2 line", reason(ladder(; level = 3)))

        res(b) = read_run(tw, fake_run("resonator_spectroscopy", "resonator_spectroscopy",
            Dict("success" => true, "full_freq" => 7.1e9, "detuning_err" => 3e4, "fwhm" => 1.8e6, "fwhm_err" => 5e4);
            params = Dict("dip_branch" => b)))
        @test [(r.observable, r.target) for r in filter_records(res("dress0"))] == [(:f_r, [:r1]), (:kappa, [:r1])]
        @test occursin("dress1 branch", reason(res("dress1")))

        imp = read_run(tw, fake_run("pair_coupler_spectroscopy_zz", "pair_coupler_spectroscopy_zz",
            Dict("success" => true, "f_c_hz" => 7.06e9, "f_c_stderr_hz" => 1e5, "alpha_hz" => nothing,
                 "alpha_stderr_hz" => nothing); target = "Q1_Q2"))
        r = only(filter_records(imp))
        @test r.observable == :f01 && r.target == [:c1] && r.value ≈ 7.06
        @test only(imp.skipped).observable == :alpha

        imp = read_run(tw, fake_run("qubit_ramsey", "ramsey", Dict("success" => true);
                                    fit = Dict("f_01_hz" => 4.9e9)); sigma = Dict("f01" => 1e-5))
        @test only(filter_records(imp)).value ≈ 4.9
    end

    @testset "flux sweeps" begin
        tw = import_twin()
        arch(experiment; stated, params = Dict(), record = Dict()) = read_run(tw, fake_run(experiment, "qubit_flux_arch",
            Dict("arch_success" => true, "redchi" => 4e-8, "sweet_spot_flux" => 0.01);
            fit = Dict("flux_offset" => stated), params, record,
            plotdata = Dict("sel_flux" => [-0.02, 0.0, 0.02], "sel_freq_hz" => [4.8e9, 4.9e9, 4.85e9],
                            "sel_used" => Int8[1, 1, 0])))
        # absolute axis; the rejected point is left out; sigma is the scatter about the fit
        rs = filter_records(arch("qubit_spectroscopy_flux"; stated = 0.01))
        @test [r.at.settings[:q1_z] for r in rs] == [-0.02, 0.0]
        @test all(r -> r.at.settings[:c1_z] == -0.05, rs)
        @test rs[1].value ≈ 4.8 && rs[1].sigma ≈ 2e-4
        # a pulse starts from the idle bias (0.1 V)
        rs = filter_records(arch("qubit_spectroscopy_flux_pulse"; stated = 0.11))
        @test [r.at.settings[:q1_z] for r in rs] ≈ [0.08, 0.1]
        # the run's own sweet spot contradicts the axis
        @test occursin("the axis is not", reason(arch("qubit_spectroscopy_flux_pulse"; stated = 0.01)))
        @test occursin("not known", reason(arch("something_new"; stated = 0.01)))
        # another line swept
        rs = filter_records(arch("qubit_spectroscopy_flux"; stated = 0.01, params = Dict("flux_component" => "zc")))
        @test [r.at.settings[:c1_z] for r in rs] == [-0.02, 0.0] && all(r -> r.at.settings[:q1_z] == 0.1, rs)
        @test occursin("no flux line called zz",
                       reason(arch("qubit_spectroscopy_flux"; stated = 0.01, params = Dict("flux_component" => "zz"))))
        # several targets sweep their own lines over the same values; on QM at the same time
        two = Dict("targets" => ["Q1", "Q2"], "backend" => "qm")              # Q2 drives c1_z here
        tw2 = import_twin(replace(NAMES, "[\"zc\"]" => "[\"zc\", \"Q2\"]"))
        run2(experiment, stated, record) = fake_run(experiment, "qubit_flux_arch",
            Dict("arch_success" => true, "redchi" => 4e-8, "sweet_spot_flux" => 0.01);
            fit = Dict("flux_offset" => stated), record,
            plotdata = Dict("sel_flux" => [-0.02, 0.0], "sel_freq_hz" => [4.8e9, 4.9e9], "sel_used" => Int8[1, 1]))
        multi(experiment, stated; t = tw2, record = two) = filter_records(read_run(t, run2(experiment, stated, record)))
        both(rs) = [(r.at.settings[:q1_z], r.at.settings[:c1_z]) for r in rs]
        @test both(multi("qubit_spectroscopy_flux", 0.01)) == [(-0.02, -0.02), (0.0, 0.0)]
        @test all(isapprox.(collect.(both(multi("qubit_spectroscopy_flux_pulse", 0.11))), [[0.08, -0.07], [0.1, -0.05]]))
        # on Qblox one after another: the other line stands at its idle bias meanwhile
        turn = merge(two, Dict("backend" => "qblox", "started_at" => "2026-12-29T00:00:00+08:00",
                               "versions" => Dict("scqat" => "0.46.0", "scqo-qblox" => "7.5.0")))
        @test both(multi("qubit_spectroscopy_flux", 0.01; record = turn)) == [(-0.02, -0.05), (0.0, -0.05)]
        # another backend is not guessed, nor is a run that does not say
        for r in (merge(two, Dict("backend" => "other")), Dict("targets" => ["Q1", "Q2"]))
            @test occursin("at the same time is not known", reason(read_run(tw2, run2("qubit_spectroscopy_flux", 0.01, r))))
        end
        # a target outside the twin changes nothing in it
        @test both(multi("qubit_spectroscopy_flux", 0.01; t = tw)) == [(-0.02, -0.05), (0.0, -0.05)]
        # a named line is the only one swept
        @test length(filter_records(arch("qubit_spectroscopy_flux"; stated = 0.01, record = two,
                                         params = Dict("flux_component" => "z1")))) == 2

        res = fake_run("resonator_spectroscopy_flux", "resonator_spectroscopy_flux", Dict("sweet_spot_flux" => 0.0);
            fit = Dict("flux_offset" => 0.0), plotdata = Dict("flux_bias" => [0.0, 0.1],
                "center_full_freq" => [7.1e9, 7.101e9], "good" => Int8[1, 1]))
        @test occursin("assign one", reason(read_run(tw, res)))
        @test [r.value for r in filter_records(read_run(tw, res; sigma = Dict("f_r" => 1e-4)))] ≈ [7.1, 7.101]
    end

    # Until 2026-12-28 both Qblox drivers played a flux pulse 1/sqrt(2) smaller than asked; the bias was right.
    @testset "volts of flux pulse on Qblox" begin
        tw = import_twin()
        at(experiment, stated; backend = "qblox", version = "7.4.0", started = "2026-12-28T12:00:00.5+08:00", kw...) =
            read_run(tw, fake_run(experiment, "qubit_flux_arch",
                Dict("arch_success" => true, "redchi" => 4e-8, "sweet_spot_flux" => 0.01); fit = Dict("flux_offset" => stated),
                record = Dict("backend" => backend, "started_at" => started,
                              "versions" => Dict("scqo-qblox" => version, "scqo-q1asm" => version)),
                plotdata = Dict("sel_flux" => [-0.02, 0.0, 0.02], "sel_freq_hz" => [4.8e9, 4.9e9, 4.85e9], "sel_used" => Int8[1, 1, 1])); kw...)
        volts(imp) = [r.at.settings[:q1_z] for r in filter_records(imp)]
        pulse, bias = "qubit_spectroscopy_flux_pulse", "qubit_spectroscopy_flux"
        asked, half = [0.08, 0.1, 0.12], 0.02 / sqrt(2)
        # before the correction: the pulse shrinks, the idle bias (0.1 V) does not, and the file says so
        imp = at(pulse, 0.11)
        @test volts(imp) ≈ [0.1 - half, 0.1, 0.1 + half]
        @test only(imp.files)[2]["pulse_scale"] ≈ 1 / sqrt(2)
        @test occursin("converted to volts at the output: x 0.70711", sprint(show, MIME"text/plain"(), imp))
        # an absolute axis was played as a pulse from the idle too
        @test volts(at(bias, 0.01)) ≈ 0.1 .+ ([-0.02, 0.0, 0.02] .- 0.1) ./ sqrt(2)
        # a later version is corrected, whenever it ran; QM never needed it
        for imp in (at(pulse, 0.11; version = "7.4.1"), at(pulse, 0.11; backend = "q1asm", version = "0.2.0"), at(pulse, 0.11; backend = "qm"))
            @test volts(imp) ≈ asked && !haskey(only(imp.files)[2], "pulse_scale")
        end
        @test volts(at(pulse, 0.11; backend = "q1asm", version = "0.1.0")) ≈ [0.1 - half, 0.1, 0.1 + half]
        # the last version before it was run both ways: the caller says which, against nothing the run says
        late = (; started = "2026-12-28T05:11:00Z")
        @test occursin("with and without the correction", reason(at(pulse, 0.11; late...)))
        @test volts(at(pulse, 0.11; late..., pulse_volts = :output)) ≈ asked
        @test volts(at(pulse, 0.11; late..., pulse_volts = :asked)) ≈ [0.1 - half, 0.1, 0.1 + half]
        @test occursin("from before", reason(at(pulse, 0.11; pulse_volts = :output)))
        @test occursin("from after", reason(at(pulse, 0.11; version = "7.5.0", pulse_volts = :asked)))
        @test occursin("must be :output or :asked", errmsg(() -> at(pulse, 0.11; pulse_volts = :old)))
        # what cannot be placed is refused
        @test occursin("does not record", reason(at(pulse, 0.11; started = "")))
        @test occursin("no standing bias", reason(at(pulse, 0.11; version = "7.0.0", started = "2026-12-20T00:00:00+08:00")))
        # a number at the idle bias has no pulse in it
        run = t1(; record = Dict("backend" => "qblox", "started_at" => late.started, "versions" => Dict("scqo-qblox" => "7.4.0")))
        @test only(filter_records(read_run(tw, run))).observable == :T1
    end

    @testset "ZZ against the coupler" begin
        names = replace(NAMES, "[\"zc\"]" => "[\"zc\", \"Q1_Q2\"]", "Q1 = \"q1\"" => "Q1 = \"q1\"\nQ2 = \"q2\"")
        t = collect(0:100) .* 80e-9                         # Nyquist limit 6.25 MHz, resolution 0.125 MHz
        zz(f0, f1; x = [-0.05, 0.0, 0.03], tw = import_twin(names)) = read_run(tw, fake_run("pair_zz_ramsey_coupler", "zz_ramsey",
            Dict("flux" => x, "f0" => f0, "f1" => f1, "zz" => [b === nothing ? nothing : b - a for (a, b) in zip(f0, f1)],
                 "zz_stderr" => fill(2e3, length(x)), "resolution_hz" => 1.25e5);
            target = "Q1_Q2", plotdata = Dict("time" => t)))
        good = ([5.0e6, 3.5e6, 1.0e6], [4.99e6, 3.49e6, 1.004e6])
        imp = zz(good...)
        rs = filter_records(imp)
        @test isempty(imp.skipped) && all(r -> r.observable == :zz && r.target == [:q1, :q2], rs)
        @test [r.value for r in rs] ≈ [-1e-5, -1e-5, 4e-6] && all(r -> r.sigma ≈ 2e-6, rs)
        @test [r.at.settings[:c1_z] for r in rs] ≈ [-0.1, -0.05, -0.02]     # a pulse on the idle bias, -0.05 V
        @test all(r -> r.at.settings[:q1_z] == 0.1, rs)
        # next to a limit, or without a fit: left out, and listed
        imp = zz([6.2e6, 3.5e6, 1.0e5], [6.19e6, 3.49e6, 2.0e5])
        @test only(filter_records(imp)).value ≈ -1e-5
        @test occursin("2 of 3 points left out", reason(imp))
        @test length(filter_records(zz([5.0e6, 3.5e6, 1.0e6], [4.99e6, nothing, 1.004e6]))) == 2
        @test occursin("may have folded", reason(zz(fill(6.2e6, 3), fill(6.2e6, 3))))
        # names: the pair must be two known elements, and must name the line of its coupler
        @test occursin("not two names", reason(zz(good...; tw = import_twin())))
        @test occursin("looked up by the target's name", reason(zz(good...; tw = import_twin(replace(names, ", \"Q1_Q2\"" => "")))))

        # Folding seen only against the neighbours: the q1_q2 scan of 2X2Q, whose last fringe
        # passed the limit of 6.58 MHz and came back at 6.35, with the sign of its ZZ turned.
        x = collect(0.0:-0.01:-0.05)
        true0 = [3.502, 4.002, 4.563, 5.214, 5.960, 6.806] .* 1e6
        true1 = true0 .- [0.0, 2.1, 11.4, 17.1, 30.7, 52.8] .* 1e3
        fold(f, limit) = f > limit ? 2limit - f : abs(f)
        seen0, seen1 = fold.(true0, 6.579e6), fold.(true1, 6.579e6)
        @test seen0[end] ≈ 6.352e6 && seen1[end] > seen0[end]
        @test Importers._unfolded(x, seen0, 1.3e5, 6.579e6) == [true, true, true, true, true, false]
        @test Importers._unfolded(reverse(x), reverse(seen0), 1.3e5, 6.579e6) == [false, true, true, true, true, true]
        # through zero, and everything behind it
        down = abs.([3.0, 2.2, 1.3, 0.3, -0.8, -2.0]) .* 1e6
        @test Importers._unfolded(x, down, 1.0e5, 6.579e6) == [true, true, true, true, false, false]
        # a smooth sweep that stays inside is kept whole
        @test all(Importers._unfolded(x[1:5], true0[1:5], 1.3e5, 6.579e6))
    end

    @testset "end to end: run folder -> records -> calibration" begin
        tw = import_twin()
        truth = with_params(device(tw), Dict(
            (:q1, :Ej_max) => Param(Fixed(18.6), :freq),
            (:q1, :flux_offset) => Param(Fixed(-0.07), :flux; scope = :cooldown),
            (:q1_z, :M, :q1) => Param(Fixed(0.86), :flux_per_voltage; scope = :cooldown),
            (:q1, :ng) => Param(Fixed(0.25), :none)))
        spec = ModelSpec(q1 = Charge(15, 4))
        x = collect(-0.1:0.05:0.1)                          # on top of the idle bias 0.1 V
        f01 = [predict(truth, :f01, :q1, OpPoint(; q1_z = 0.1 + v, c1_z = -0.05), spec) for v in x]
        drive = 5.0e9
        imp = read_run(tw, fake_run("qubit_ramsey_flux_pulse", "qubit_ramsey_flux_pulse",
            Dict("success" => true, "drive_freq_hz" => drive, "flux_bias" => x,
                 "delta_f_hz" => f01 .* 1e9 .- drive, "delta_f_stderr_hz" => fill(3e3, 5), "valid" => ones(Int, 5),
                 "fold_suspected" => 0, "apex_flux" => nothing)))
        import_records!(tw, imp)
        cal = calibrate(tw; free = ["q1.Ej_max", "q1.flux_offset", "q1_z.M.q1"], spec,
                        records = records(tw; observable = :f01, target = :q1),
                        nuisance = Dict("q1.ng" => Profile(3)))
        commit!(tw, cal)
        back = device(tw)
        # Ec and d are held at their design values, which are the true ones here
        @test nominal(back, :q1, :Ej_max) ≈ 18.6 atol = 1e-4
        @test nominal(back, :q1, :flux_offset) ≈ -0.07 atol = 1e-4
        @test nominal(back.controls[:q1_z].M[:q1]) ≈ 0.86 atol = 1e-3
        @test occursin("qubit_ramsey_flux_pulse", only(version_info(tw, "v0001")["records"]))
    end
end
