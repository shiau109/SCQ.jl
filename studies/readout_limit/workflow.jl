# How many photons a readout may use. Above some power the drive in the resonator brings the qubit's level into resonance with a
# high one, and the readout itself throws the qubit there. Which power depends on the offset charge, and the offset charge wanders:
# this study plays the readout pulse at every power and every offset charge, and reports the power that is safe for all of them.

module ReadoutLimit

using SCQ, LinearAlgebra
using SCQ.Readout: Resonator, Shape, SHAPE_KEYS, filling, wave, resonator_of, read_shape

# ---------------------------------------------------------------------------
# The case
# ---------------------------------------------------------------------------

function read_case(dir)
    c = open_case(dir; sections = ("read", "pulse", "power", "charge", "limit", "drive", "field"), together = false)
    r = section(c, "read"; required = ("qubit", "resonator"), optional = ("freq",))
    q, res = task_element(c, r["qubit"], "[read] qubit"), task_element(c, r["resonator"], "[read] resonator")
    element(c.device, res).type == "resonator" || throw(ArgumentError("[read] $res is not a resonator"))
    c.spec.reps[q] isa Charge || throw(ArgumentError("[model] $q must be Charge(ncut, nlevels): the other models have no offset charge"))
    unknown = setdiff(keys(get(c.task, "field", Dict())), [string(res)])
    isempty(unknown) || throw(ArgumentError("[field] names $(join(unknown, ", ")); this study reads $res only"))
    shape = read_shape(section(c, "pulse"; required = ("length",), optional = SHAPE_KEYS[2:end]))
    photons = axis(section(c, "power"; required = ("photons",))["photons"], "[power] photons")
    all(>(0), photons) && issorted(photons) && allunique(photons) || throw(ArgumentError("[power] photons must be positive and rising"))
    ngs = axis(get(section(c, "charge"; optional = ("ng",)), "ng", collect(0:0.025:0.5)), "[charge] ng")
    allowed = Float64(get(section(c, "limit"; optional = ("lost",)), "lost", 0.01))
    0 < allowed < 1 || throw(ArgumentError("[limit] lost is a share between 0 and 1"))
    d = section(c, "drive"; optional = ("amp_step", "stark"))
    step = Float64(get(d, "amp_step", 0.005))
    step > 0 || throw(ArgumentError("[drive] amp_step must be positive"))
    stark = nothing
    if haskey(d, "stark")
        x = check_keys(d["stark"], "[drive] stark"; required = ("photons", "shift"))
        all(v -> v isa Real && v > 0, values(x)) || throw(ArgumentError("[drive] stark: photons and shift (GHz, how far the 0-1 line moves) must be positive"))
        stark = (photons = Float64(x["photons"]), shift = Float64(x["shift"]))
    else
        n = count(k -> Set(c.device.couplings[k].between) == Set((q, res)), coupling_names(c.device))
        n == 1 || throw(ArgumentError("expected one coupling between $q and $res, found $n; or give [drive] stark"))
    end
    return (; c, q, res, shape, photons, ngs, allowed, step, stark, freq = get(r, "freq", nothing), only_q = ModelSpec(q => c.spec.reps[q]))
end

qubit_at(k, ng) = assemble(k.c.device, at_point(k.c.op, k.q; ng), k.only_q)

# ---------------------------------------------------------------------------
# The drive
# ---------------------------------------------------------------------------

"""
    amplitude_of_shift(sys, X, f_d, shift; step, top) -> GHz

The drive amplitude `A` of `A cos(2 pi f_d t) X` that moves the 0-1 line by `shift` (GHz, either way): the two quasienergies
followed from no drive on.
"""
function amplitude_of_shift(sys, X, f_d, shift; step = 0.01, top = 4.0)
    amps = collect(0:step:top)
    b = floquet_basis(sys.H0, X, f_d, amps)
    l = track(b, Matrix{ComplexF64}(I, size(sys.H0)...)[:, 1:2]; reference = "adiabatic")
    line, before = 0.0, 0.0
    for i in 2:length(amps)
        d = (b.quasi[i, l[i, 2]] - b.quasi[i, l[i, 1]]) - (b.quasi[i-1, l[i-1, 2]] - b.quasi[i-1, l[i-1, 1]])
        line += mod(d + f_d / 2, f_d) - f_d / 2
        abs(line) >= shift && return amps[i-1] + step * (shift - abs(before)) / (abs(line) - abs(before))
        before = line
    end
    throw(ArgumentError("no drive up to $top GHz moves the 0-1 line by $shift GHz"))
end

"""The one-period propagators of the driven qubit on a grid of amplitudes: `U[:, :, i]` at `(i - 1) * step`."""
function propagators(sys, X, f_d, top, step)
    b = floquet_basis(sys.H0, X, f_d, collect(0:ceil(Int, top / step)+1) .* step)
    U = Array{ComplexF64}(undef, size(X)..., length(b.amps))
    for i in eachindex(b.amps)
        V = transpose(b.modes[i, :, :])
        U[:, :, i] = V * Diagonal(cis.(-2pi .* b.quasi[i, :] ./ f_d)) * V'
    end
    return U
end

"""
    played(U, step, amps, s) -> population of every level

The qubit from level `s` (0, 1) under one amplitude for each period of the drive. Between two amplitudes of the grid the propagator is
taken on the straight line between theirs, which is off by the square of the step: 1e-4 over a pulse, and the state is normalized.
(Playing the two grid points in turn instead would modulate the drive, and a modulation at f_d - f01 drives the qubit.)
"""
function played(U, step, amps, s)
    psi, low, high = (zeros(ComplexF64, size(U, 1)) for _ in 1:3)
    psi[s+1] = 1
    for a in amps
        x = a / step
        i = clamp(floor(Int, x), 0, size(U, 3) - 2)
        mul!(low, view(U, :, :, i + 1), psi)
        mul!(high, view(U, :, :, i + 2), psi)
        w = x - i
        @. psi = (1 - w) * low + w * high
    end
    p = abs2.(psi)
    return p ./ sum(p)
end

# ---------------------------------------------------------------------------
# The limit
# ---------------------------------------------------------------------------

"""
The largest of `xs` up to which `lost` never exceeds `allowed`: `(value, index)`; `(0.0, 0)` when already the first does, and the index of
the last one when none does.
"""
function safe_up_to(xs, lost, allowed)
    i = findfirst(>(allowed), lost)
    i === nothing && return last(xs), length(xs)
    return i == 1 ? (0.0, 0) : (xs[i-1], i - 1)
end

function run_case(dir)
    k = read_case(dir)
    own, f_r, chi, gain = resonator_of(k.c, k.q, k.res)
    tone = k.freq === nothing ? f_r - chi : Float64(k.freq)
    T = 1 / tone
    settle = log(1e3) / (2pi * own.kappa)                         # until a thousandth of the photons is left
    unit = [abs.(filling(own, s, tone, wave(own, tone, 1.0), k.shape; stop = k.shape.length + settle, dt = T)) for s in 0:1]
    if k.stark === nothing
        name = only(filter(n -> Set(k.c.device.couplings[n].between) == Set((k.q, k.res)), coupling_names(k.c.device)))
        g = nominal(k.c.device, name, :g)
    else
        sys = qubit_at(k, 0.25)
        g = amplitude_of_shift(sys, sys.locals[k.q].Q, tone, k.stark.shift) / (2sqrt(k.stark.photons))
    end
    top = 2g * sqrt(last(k.photons)) * maximum(maximum, unit)
    n = k.c.spec.reps[k.q].nlevels
    println("readout_limit: $(k.q) read at $(round(tone; digits = 5)) GHz for $(k.shape.length) ns, $(length(k.photons)) powers up to $(last(k.photons)) photons, ",
            "$(length(k.ngs)) offset charges, $n levels; drive $(round(2g * 1e3; digits = 1)) MHz times the root of the photons")
    P = zeros(n, length(k.photons), length(k.ngs), 2)
    E = zeros(n, length(k.ngs))
    for (m, ng) in enumerate(k.ngs)
        sys = qubit_at(k, ng)
        E[:, m] = sys.locals[k.q].E
        U = propagators(sys, sys.locals[k.q].Q, tone, top, k.step)
        jobs = [(j, s) for j in eachindex(k.photons) for s in 1:2]
        Threads.@threads :dynamic for (j, s) in jobs
            P[:, j, m, s] = played(U, k.step, 2g * sqrt(k.photons[j]) .* unit[s], s - 1)
        end
    end
    lost = [1 - P[s, j, m, s] for j in eachindex(k.photons), m in eachindex(k.ngs), s in 1:2]
    worst, mean_ = dropdims(maximum(lost; dims = 2); dims = 2), dropdims(sum(lost; dims = 2); dims = 2) ./ length(k.ngs)

    peak = [maximum(u)^2 for u in unit]                          # of the photon number, for one steady photon with the qubit in 0
    data = Dict{String,Any}("photons" => (k.photons, ""), "ng" => (k.ngs, ""), "lost" => (lost, ""), "population" => (P, ""), "worst" => (worst, ""),
        "average" => (mean_, ""), "energy" => (E, "GHz"), "tone" => (tone, "GHz"), "drive" => (2g, "GHz"), "peak" => (peak, ""))
    say(x, i) = i == 0 ? "none: below $(first(k.photons))" : i == length(k.photons) ? "at least $(round(x; digits = 1))" : string(round(x; digits = 1))
    limits = zeros(2, 2)
    println("  photons (steady, qubit in 0) up to which the readout moves the qubit in at most ", round(100k.allowed; digits = 2), " % of the shots")
    println("    prepared   at every offset charge    averaged over them    what happens first above")
    for s in 1:2
        (x, i), (y, j) = safe_up_to(k.photons, worst[:, s], k.allowed), safe_up_to(k.photons, mean_[:, s], k.allowed)
        limits[s, :] = [x, y]
        why = ""
        if i < length(k.photons)
            m = argmax(lost[i+1, :, s])
            to = argmax([l == s ? -1.0 : P[l, i+1, m, s] for l in 1:n])
            why = "ng $(round(k.ngs[m]; digits = 3)): to level $(to - 1), " * (to > 2 ? "$(round(Int, (E[to, m] - E[s, m]) / tone)) photons of the drive" : "the other state")
            data["first_to_$(s - 1)"], data["first_ng_$(s - 1)"] = (to - 1, ""), (k.ngs[m], "")
        end
        println("    ", rpad(s - 1, 11), rpad(say(x, i), 26), rpad(say(y, j), 22), why)
    end
    data["limit"], data["limit_average"] = (limits[:, 1], ""), (limits[:, 2], "")
    dbm(x) = gain === nothing || x == 0 ? NaN : 10log10(wave(own, tone, x)^2 / gain)
    strict, usual = minimum(limits[:, 1]), minimum(limits[:, 2])
    with_dbm(x) = "$(round(x; digits = 1)) photons" * (isnan(dbm(x)) ? "" : " ($(round(dbm(x); digits = 1)) dBm at the instrument)")
    println("  -> for both states: up to ", with_dbm(usual), " on average over the offset charge, up to ", with_dbm(strict), " at every one of these $(length(k.ngs))")
    println("     the pulse peaks at ", round(peak[1]; digits = 2), " and ", round(peak[2]; digits = 2), " times the plateau (qubit in 0, in 1)")
    gain === nothing || (data["limit_dbm"] = ([dbm(strict), dbm(usual)], "dBm"))
    # above the limit the qubit is lost whatever it goes to; up to the first loss every level that it reaches must be in the model
    first_bad = min(length(k.photons), minimum(s -> safe_up_to(k.photons, worst[:, s], k.allowed)[2], 1:2) + 1)
    high = maximum(P[n, 1:first_bad, :, :])
    high > k.allowed / 2 && println("  WARNING: near the limit up to $(round(100high; digits = 1)) % end in the highest level of the model; give $(k.q) more levels")
    out = write_result(results_path(k.c), case_provenance(k.c), data; attrs = Dict{String,Any}("read" => string(k.q), "length_ns" => k.shape.length, "allowed" => k.allowed))
    println("  -> ", out)
    return out
end

end # module ReadoutLimit
