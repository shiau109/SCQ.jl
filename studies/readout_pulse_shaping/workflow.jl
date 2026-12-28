# The field in a readout resonator under a shaped pulse, for the qubit in |0> and in |1>. The two
# resonator frequencies are the dressed ones of the twin.

module ReadoutPulse

using SCQ

function read_case(dir)
    c = open_case(dir; sections = ("readout", "pulse"))
    r = section(c, "readout"; required = ("qubit", "resonator", "line", "t_end", "dt"))
    p = section(c, "pulse"; required = ("shape", "Du"), optional = ("ti", "first", "third", "phase_correction"))
    pulse = Pulse(p["shape"]; (Symbol(k) => v for (k, v) in p if k != "shape")...)
    q, res = task_element(c, r["qubit"], "[readout] qubit"), task_element(c, r["resonator"], "[readout] resonator")
    return (; c, r, pulse, q, res)
end

function run_case(dir)
    (; c, r, pulse, q, res) = read_case(dir)
    sys = assemble(c.device, c.op, c.spec)
    drive = only(x for x in sys.drives if x.line == Symbol(r["line"]))
    sp = diagonalize(sys)
    f = [predict(sp, :f_r, res), predict(sp, :f_r, res; given = Dict(q => 1))]
    kappa = predict(sys, :kappa, res)
    t = collect(0:Float64(r["dt"]):Float64(r["t_end"]))
    runs = [pulsed_field(x - drive.freq, kappa, drive.rabi, pulse) for x in f]
    field = [a(s) for (a, _) in runs, s in t]
    v = [runs[1][2](s) for s in t]
    out = write_result(results_path(c), case_provenance(c), Dict(
        "t" => (t, "ns"), "field_re" => (real(field), ""), "field_im" => (imag(field), ""),
        "envelope_re" => (real(v), ""), "envelope_im" => (imag(v), ""), "f_r" => (f, "GHz")),
        attrs = Dict("kappa" => kappa, "f_drive" => drive.freq, "edges" => field_edges(pulse)))
    println("readout_pulse_shaping: at most $(round(maximum(abs2, field); digits = 1)) photons, ",
            "$(round(abs2(field[1, end]); sigdigits = 3)) left at the end -> ", out)
    return out
end

end # module ReadoutPulse
