# What reading one qubit does to the others. All readout resonators hang on one feedline, so the tone for one of them reaches
# every other one off its resonance: little stays there, but the edges of the pulse make it ring, and the photons turn and
# dephase the qubit of that resonator.

module ReadoutNeighbours

using SCQ, LinearAlgebra

include("field.jl")

"""
A resonator as the twin gives it, or as `[field.<resonator>]` says it was measured: `(resonator, f_r, chi, gain)`. `gain`: the power of
the wave that arrives (photons per ns) for each mW at the instrument, from `calibration`; `nothing` without one.
"""
function resonator_of(c, q, r)
    fields = get(c.task, "field", Dict{String,Any}())
    x = check_keys(get(fields, string(r), Dict{String,Any}()), "[field.$r]"; optional = ("f_r", "chi", "kappa", "filter", "calibration"))
    all(v -> v[2] isa Real && !(v[2] isa Bool), filter(v -> !(v[1] in ("filter", "calibration")), collect(x))) || throw(ArgumentError("[field.$r]: f_r, chi and kappa are numbers in GHz"))
    pair = ModelSpec(q => c.spec.reps[q], r => c.spec.reps[r])
    ask(obs, targets) = predict(c.device, obs, targets, c.op, pair)
    f0 = haskey(x, "f_r") ? Float64(x["f_r"]) : ask(:f_r, [r])
    chi = haskey(x, "chi") ? Float64(x["chi"]) : ask(:chi, [q, r])
    f1 = f0 - 2chi
    if haskey(x, "filter")
        haskey(x, "kappa") && throw(ArgumentError("[field.$r]: give kappa or filter: behind a filter the line width follows from it"))
        p = check_keys(x["filter"], "[field.$r] filter"; required = ("freq", "kappa", "j"))
        all(v -> v isa Real && v > 0, values(p)) || throw(ArgumentError("[field.$r] filter: freq, kappa and j must be positive"))
        filter_ = (freq = Float64(p["freq"]), kappa = Float64(p["kappa"]), j = Float64(p["j"]))
        bare0, bare1 = behind_filter(f0, filter_), behind_filter(f1, filter_)
        out = Resonator(bare0, bare1, resonance(bare0, filter_)[2], 0.0, filter_)
    elseif haskey(x, "kappa")
        out = Resonator(f0, f1, Float64(x["kappa"]), 0.0, nothing)
    else
        lost = nominal(c.device, r, :kappa_int)
        out = Resonator(f0, f1, lost + nominal(c.device, r, :kappa_ext), lost, nothing)
    end
    haskey(x, "calibration") || return out, f0, chi, nothing
    k = check_keys(x["calibration"], "[field.$r] calibration"; required = ("photons", "dbm", "tone"))
    all(v -> v isa Real, values(k)) && k["photons"] > 0 || throw(ArgumentError("[field.$r] calibration: photons (positive), dbm and tone are numbers"))
    return out, f0, chi, wave(out, Float64(k["tone"]), Float64(k["photons"]))^2 / 10^(k["dbm"] / 10)
end

const SHAPE_KEYS = ("length", "edge", "ringup", "ringup_ratio", "ringdown", "ringdown_ratio")

function read_shape(x)
    check_keys(x, "[pulse]"; required = ("length",), optional = SHAPE_KEYS[2:end])
    p = Shape(; (Symbol(k) => Float64(v) for (k, v) in x)...)
    p.length > 0 && min(p.edge, p.ringup, p.ringdown) >= 0 || throw(ArgumentError("[pulse] times must not be negative, and length must be positive"))
    p.ringup + p.ringdown + 2p.edge <= p.length || throw(ArgumentError("[pulse] ringup, ringdown and two edges do not fit in $(p.length) ns"))
    return p
end

function read_case(dir)
    c = open_case(dir; sections = ("read", "neighbours", "pulse", "wait", "field", "scan"), together = false)
    r = section(c, "read"; required = ("qubit", "resonator"), optional = ("freq", "photons", "dbm"))
    q, res = task_element(c, r["qubit"], "[read] qubit"), task_element(c, r["resonator"], "[read] resonator")
    haskey(c.task, "neighbours") && !isempty(c.task["neighbours"]) || throw(ArgumentError("[neighbours] is missing: qubit = \"its resonator\" for every other qubit on the feedline"))
    near = [(task_element(c, a, "[neighbours]"), task_element(c, b, "[neighbours] $a")) for (a, b) in sort!(collect(c.task["neighbours"]))]
    pairs_ = [(q, res); near]
    allunique(first.(pairs_)) && allunique(last.(pairs_)) || throw(ArgumentError("[read] and [neighbours] name a qubit or a resonator twice"))
    for (a, b) in pairs_
        element(c.device, b).type == "resonator" || throw(ArgumentError("$b is not a resonator"))
        occursin("transmon", element(c.device, a).type) || throw(ArgumentError("$a is not a transmon"))
    end
    unknown = setdiff(keys(get(c.task, "field", Dict())), string.(last.(pairs_)))
    isempty(unknown) || throw(ArgumentError("[field] names $(join(unknown, ", ")), which [read] and [neighbours] do not use"))
    haskey(r, "photons") != haskey(r, "dbm") || throw(ArgumentError("[read] takes either photons or dbm"))
    get(r, "photons", 1) isa Real && get(r, "photons", 1) > 0 && get(r, "dbm", 0) isa Real || throw(ArgumentError("[read] photons must be a positive number, dbm a number"))
    calibrated(b) = haskey(get(get(c.task, "field", Dict()), string(b), Dict()), "calibration")
    haskey(r, "dbm") && !calibrated(res) && throw(ArgumentError("[read] dbm needs [field.$res] calibration; or give photons"))
    shape = read_shape(section(c, "pulse"; required = ("length",), optional = SHAPE_KEYS[2:end]))
    w = section(c, "wait"; optional = ("after", "x180"))
    after = Float64(get(w, "after", 300.0))
    after >= 0 || throw(ArgumentError("[wait] after must not be negative"))
    stop = shape.length + after
    flips = Float64.(get(w, "x180", Float64[]))
    all(t -> 0 < t < stop, flips) || throw(ArgumentError("[wait] x180 pulses must lie between 0 and the end of the window, $stop ns"))
    scan = nothing
    if haskey(c.task, "scan")
        s = section(c, "scan"; required = ("steps",), optional = ("ratios",))
        steps, ratios = axis(s["steps"], "[scan] steps"), axis(get(s, "ratios", [0.5]), "[scan] ratios")
        all(>=(0), steps) && 2maximum(steps) + 2shape.edge <= shape.length || throw(ArgumentError("[scan] a step at either end of $(maximum(steps)) ns does not fit in the pulse"))
        scan = (; steps, ratios)
    end
    return (; c, q, res, near, shape, stop, flips, scan, photons = get(r, "photons", nothing), dbm = get(r, "dbm", nothing), freq = get(r, "freq", nothing))
end

"""
The numbers of every neighbour for one shape of the pulse, and how well that pulse tells the read qubit's states apart. `waves`: the
wave that arrives at the read resonator, and at each neighbour's.
"""
function read_with(k, own, others, tone, waves, shape; flips = k.flips)
    a = disturb(own, tone, waves[1], shape; k.stop)
    return (; others = [disturb(r, tone, b, shape; k.stop, flips) for (r, b) in zip(others, waves[2:end])], a.apart, a.left)
end

"""The step at either end, up to `longest` ns, whose two halves cancel at a distance `d` (GHz) from the tone."""
cancelling(d, longest) = [(n + 0.5) / abs(d) for n in 0:20 if (n + 0.5) / abs(d) <= longest]

function run_case(dir)
    k = read_case(dir)
    own, f_own, chi_own, gain = resonator_of(k.c, k.q, k.res)
    all_ = [resonator_of(k.c, q, r) for (q, r) in k.near]
    others, f_r, chi = [x[1] for x in all_], [x[2] for x in all_], [x[3] for x in all_]
    tone = k.freq === nothing ? f_own - chi_own : Float64(k.freq)         # halfway between the two states
    b = k.photons === nothing ? sqrt(gain * 10^(k.dbm / 10)) : wave(own, tone, k.photons)
    photons = (b / wave(own, tone, 1.0))^2
    # the same tone may arrive stronger at one resonator than at another; without both calibrations it is taken to be the same
    stronger = [gain === nothing || x[4] === nothing ? 1.0 : x[4] / gain for x in all_]
    waves = [b; b .* sqrt.(stronger)]
    now = read_with(k, own, others, tone, waves, k.shape)
    free = read_with(k, own, others, tone, waves, k.shape; flips = ())
    pc(x) = string(round(100x; digits = 3))
    rad(x) = (y = round(x; digits = 3); y == 0 ? 0.0 : y)
    println("readout_neighbours: reading $(k.q) at $(round(tone; digits = 5)) GHz with $(round(photons; digits = 1)) photons for $(k.shape.length) ns; ",
            round(now.left; sigdigits = 2), " photons left after ", k.stop, " ns")
    println("    qubit   resonator from the tone   chi, line width (MHz)   power of the wave   most photons   phase (rad)   phase flip (%)",
            isempty(k.flips) ? "" : "   with its x180s: phase, flip")
    for (i, (q, _)) in enumerate(k.near)
        println("    ", rpad(q, 8), lpad(round(1e3 * (f_r[i] - tone); digits = 1), 12), " MHz", lpad(round(1e3chi[i]; digits = 2), 16), ", ", rpad(round(1e3others[i].kappa; digits = 2), 6),
                lpad(round(stronger[i]; digits = 2), 14) * " x", lpad(round(free.others[i].peak; digits = 3), 16), lpad(rad(angle(free.others[i].coherence)), 14), lpad(pc(flipped(free.others[i])), 14),
                isempty(k.flips) ? "" : lpad(rad(angle(now.others[i].coherence)), 18) * lpad(pc(flipped(now.others[i])), 10))
    end
    guess = [string(q) for ((q, _), x) in zip(k.near, all_) if gain === nothing || x[4] === nothing]
    isempty(guess) || println("    ", join(guess, ", "), ": the wave is taken to be as strong as at ", k.res, ", for want of a calibration of both")
    data = Dict{String,Any}("neighbour" => ([string(q) for (q, _) in k.near], ""), "f_r" => (f_r, "GHz"), "chi" => (chi, "GHz"), "kappa" => ([r.kappa for r in others], "GHz"),
        "phase" => ([angle(d.coherence) for d in free.others], "rad"), "flip" => (flipped.(free.others), ""), "peak" => ([d.peak for d in free.others], ""),
        "phase_x180" => ([angle(d.coherence) for d in now.others], "rad"), "flip_x180" => (flipped.(now.others), ""), "tone" => (tone, "GHz"), "left" => (now.left, ""),
        "photons" => (photons, ""), "wave" => (stronger, ""))
    if k.scan !== nothing
        s = k.scan
        plain = read_with(k, own, others, tone, waves, Shape(; k.shape.length, k.shape.edge))
        R = [read_with(k, own, others, tone, waves, Shape(; k.shape.length, k.shape.edge, ringup = x, ringdown = x, ringup_ratio = y, ringdown_ratio = y)) for x in s.steps, y in s.ratios]
        F = [flipped(R[i, j].others[n]) for n in eachindex(others), i in eachindex(s.steps), j in eachindex(s.ratios)]
        signal = [sqrt(x.apart / plain.apart) for x in R]
        data["scan_step"], data["scan_ratio"], data["scan_flip"], data["scan_signal"] = (s.steps, "ns"), (s.ratios, ""), (F, ""), (signal, "")
        data["scan_left"], data["scan_phase"] = ([x.left for x in R], ""), ([angle(R[i, j].others[n].coherence) for n in eachindex(others), i in eachindex(s.steps), j in eachindex(s.ratios)], "rad")
        worst = dropdims(maximum(F; dims = 1); dims = 1)
        i, j = Tuple(argmin(worst))
        n = argmax(flipped.(plain.others))
        println("  a lower step at both ends: the worst neighbour's phase flip ", pc(maximum(flipped.(plain.others))), " % -> ", pc(worst[i, j]), " % with ",
                s.steps[i], " ns at ", s.ratios[j], " of the plateau; the signal of ", k.q, " is ", round(signal[i, j]; digits = 3), " of what it was")
        println("  steps at half height that cancel at ", k.near[n][1], "'s resonator: ", join(round.(cancelling(others[n].f0 - tone, maximum(s.steps)); digits = 1), ", "), " ns")
    end
    out = write_result(results_path(k.c), case_provenance(k.c), data; attrs = Dict{String,Any}("read" => string(k.q),
        "length_ns" => k.shape.length, "window_ns" => k.stop, "x180_ns" => string(k.flips)))
    println("  -> ", out)
    return out
end

end # module ReadoutNeighbours
