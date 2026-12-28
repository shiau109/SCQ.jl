"""
    Importers

Measured runs -> records (docs/design/digital_twin.md, sec. 9). The unit of
import is one SCQO run folder, because an scqat `*_metadata.json` alone does
not say which element it is about, in which cooldown, or at which bias:

    <run>/record.json             run id, experiment, cooldown, outcome per target, versions
    <run>/parameters.json         the swept line, the analysis options
    <run>/device_before.json      the idle bias of every flux line
    <run>/result.json             the run's own answer (`fit`, per target)
    <run>/analysis/<target>/<estimator>_metadata.json, <estimator>_plotdata.nc

`IMPORTERS` is the table: one entry per scqat estimator, saying which key is
which observable, in which unit, with which sigma. Nothing is guessed: a value
that cannot be placed (no sigma, no bias, a failed fit, an unclear axis) is
skipped and listed with the reason.

    imp = read_run(tw, "<run folder>"; sigma = Dict("chi" => 5e-5))   # writes nothing
    import_records!(tw, imp)                                          # writes records/*.toml

The names of the instrument side are translated by `scqo.toml` in the twin
directory (see `read_names`).
"""
module Importers

using JSON, HDF5, TOML, SHA, Dates
using ..Params
using ..Devices
using ..Controls
using ..Records
using ..Twins
import ..Twins: import_records!

export ScqoNames, read_names, read_run, RunImport, Skipped, IMPORTERS

# ---------------------------------------------------------------------------
# Names
# ---------------------------------------------------------------------------

"""
    ScqoNames

The translation from SCQO names to twin names. `flux_lines` maps a twin flux
line to every name SCQO has used for it (they changed over time).
"""
struct ScqoNames
    device::String
    elements::Dict{String,Symbol}
    resonators::Dict{String,Symbol}
    couplers::Dict{String,Symbol}
    flux_lines::Dict{Symbol,Vector{String}}
end

const _NAME_TABLES = ("elements", "resonators", "couplers", "flux_lines")

"""
    read_names(tw) -> ScqoNames

Read and check `<twin>/scqo.toml`:

```toml
device = "5Q4C"            # runs of any other device are refused

[elements]                 # SCQO target = transmon of the twin
q1 = "q1"
[resonators]               # SCQO target = its readout resonator
q1 = "r1"
[couplers]                 # SCQO pair = its coupler element
q1_q2 = "c12"
[flux_lines]               # flux line of the twin = the names SCQO uses for it
q1_z  = ["z1", "q1_z", "q1"]
c12_z = ["zc12", "q1_q2_c_z", "q1_q2_c", "q1_q2"]
```

Every flux line of the twin must be listed: a bias that is left out of a
record would be read as 0 V. A sweep that names no line is one of the target's
own line and is looked up by the target's name, so list that too: the qubit
(`q1`), or the pair (`q1_q2`) for the line of its coupler.
"""
function read_names(tw::Twin)
    path = joinpath(tw.root, "scqo.toml")
    isfile(path) || throw(ArgumentError("$path is missing; it translates SCQO names to twin names (see read_names)"))
    raw = TOML.parsefile(path)
    bad = setdiff(collect(keys(raw)), ("device", _NAME_TABLES...))
    isempty(bad) || throw(ArgumentError("scqo.toml: unknown key(s) $(join(sort!(bad), ", "))"))
    haskey(raw, "device") || throw(ArgumentError("scqo.toml: missing `device`"))
    d = device(tw; version = "design")

    function table(key, types)
        out = Dict{String,Symbol}()
        for (k, v) in get(raw, key, Dict{String,Any}())
            v isa AbstractString && haskey(d.elements, Symbol(v)) || throw(ArgumentError(
                "scqo.toml: $key.$k = $(repr(v)) is not an element of the design"))
            element(d, Symbol(v)).type in types || throw(ArgumentError(
                "scqo.toml: $key.$k = $v is a $(element(d, Symbol(v)).type), expected $(join(types, " or "))"))
            out[k] = Symbol(v)
        end
        return out
    end
    transmons = ("transmon", "tunable_transmon")

    lines = Dict{Symbol,Vector{String}}()
    for (k, v) in get(raw, "flux_lines", Dict{String,Any}())
        get(d.controls, Symbol(k), nothing) isa FluxLine || throw(ArgumentError(
            "scqo.toml: flux_lines.$k is not a flux line of the design"))
        names = v isa AbstractString ? [v] : v
        names isa AbstractVector && !isempty(names) && all(x -> x isa AbstractString, names) ||
            throw(ArgumentError("scqo.toml: flux_lines.$k must be a name or a list of names"))
        lines[Symbol(k)] = String.(names)
    end
    all_names = reduce(vcat, values(lines); init = String[])
    allunique(all_names) || throw(ArgumentError("scqo.toml: a name appears on two flux lines"))
    missing_ = sort!([String(k) for (k, c) in d.controls if c isa FluxLine && !haskey(lines, k)])
    isempty(missing_) || throw(ArgumentError(
        "scqo.toml: flux_lines does not list $(join(missing_, ", ")); its bias would be read as 0 V"))
    return ScqoNames(String(raw["device"]), table("elements", transmons),
                     table("resonators", ("resonator",)), table("couplers", transmons), lines)
end

# ---------------------------------------------------------------------------
# The table
# ---------------------------------------------------------------------------

"""A reason not to import something; becomes a `Skipped` entry."""
struct Refuse <: Exception
    reason::String
end

refuse(msg) = throw(Refuse(msg))

"""
    Reading

What an importer may use for one target: the estimator's metadata, its
plot-data path, the run's `fit` of the target and the run parameters.
"""
struct Reading
    meta::AbstractDict
    plotdata::String
    fit::AbstractDict
    params::AbstractDict
end

"""One number per target, measured at the idle bias. `sigma = nothing`: scqat gives none."""
struct Scalar
    observable::Symbol
    target::Symbol                     # :element, :resonator, :coupler, :pair or :readout ([element, resonator])
    value::String
    sigma::Union{String,Nothing}
    unit::String
end

"""One number per point of a flux sweep; `flux`, `value`, `sigma`, `use` name equal-length arrays."""
struct Points
    observable::Symbol
    target::Symbol
    flux::String
    value::String
    sigma::Union{String,Nothing}
    use::String
    unit::String
    center::String                     # the sweet spot on the swept axis, to check the axis
end

"""
An estimator's entry: `prepare(reading)` returns the dictionary the rows read
from (default: the metadata), or calls `refuse`.
"""
struct Importer
    rows::Vector{Union{Scalar,Points}}
    prepare::Function
end

function _succeeded(r::Reading)
    get(r.meta, "success", false) == true || refuse("the estimator reports no success")
    return r.meta
end

_number(x) = x isa Real && !(x isa Bool) && isfinite(x)

# One qubit line. Several peaks: the one the run itself chose as f01.
function _one_peak(r::Reading)
    peaks = get(r.meta, "peaks", Any[])
    isempty(peaks) && refuse("no peak was found")
    if length(peaks) > 1
        f = get(r.fit, "f_01_hz", nothing)
        _number(f) || refuse("$(length(peaks)) peaks, and the run does not say which is f01")
        peaks = filter(p -> _number(get(p, "full_freq", nothing)) && abs(p["full_freq"] - f) < 1.0, peaks)
        length(peaks) == 1 || refuse("no single peak matches the run's f_01_hz")
    end
    return only(peaks)
end

# The 1-2 line in absolute frequency; the centre when it is a charge-parity doublet.
function _ladder(r::Reading)
    m = _succeeded(r)
    get(m, "level", nothing) == 2 || refuse("not the 1-2 line (level = $(get(m, "level", nothing)))")
    f = get(m, "line_full_freq", nothing)
    _number(f) || refuse("no absolute frequency")
    if get(m, "doublet", false) == true
        f += m["doublet_centre"] - m["line_detuning"]
    end
    peak = m["peaks"][m["chosen_peak"] + 1]           # Python index
    return Dict("f12_hz" => f, "f12_err_hz" => get(peak, "detuning_err", nothing))
end

# Resonator with the qubit in |0>.
function _dress0(r::Reading)
    m = _succeeded(r)
    b = get(r.params, "dip_branch", nothing)
    b === nothing || b == "dress0" || refuse("the dip is the $b branch, not the resonator with the qubit in |0>")
    return m
end

function _dressed_pair(r::Reading)
    get(r.meta, "dip_fit_success", false) == true || refuse("no dressed-frequency fit in this run")
    return r.meta
end

# The run states the absolute f01; the estimator only knows the fringe.
function _ramsey(r::Reading)
    _succeeded(r)
    return r.fit
end

function _plotdata(r::Reading, keys_)
    isfile(r.plotdata) || refuse("no plot data file $(basename(r.plotdata))")
    return h5open(r.plotdata, "r") do f
        out = Dict{String,Any}()
        for k in keys_
            haskey(f, k) || refuse("the plot data has no $k")
            out[k] = vec(read(f[k]))
        end
        out
    end
end

# The points the arch fit kept. Their sigma is the scatter about that fit,
# sqrt(redchi) (redchi is in GHz^2, per degree of freedom): scqat gives no
# error per point.
function _arch(r::Reading)
    get(r.meta, "arch_success", false) == true || refuse("the arch fit failed")
    rc = get(r.meta, "redchi", nothing)
    _number(rc) && rc > 0 || refuse("the arch fit reports no scatter (redchi)")
    d = _plotdata(r, ("sel_flux", "sel_freq_hz", "sel_used"))
    d["scatter_hz"] = fill(sqrt(rc) * 1e9, length(d["sel_flux"]))
    d["center"] = get(r.meta, "sweet_spot_flux", nothing)
    return d
end

function _ramsey_flux(r::Reading)
    m = _succeeded(r)
    Bool(get(m, "fold_suspected", 0)) && refuse("the fringe may have folded through zero")
    _number(get(m, "drive_freq_hz", nothing)) || refuse("no drive frequency")
    f01 = [_number(x) ? m["drive_freq_hz"] + x : NaN for x in m["delta_f_hz"]]
    return merge(Dict{String,Any}(m), Dict("f01_hz" => f01, "center" => get(m, "apex_flux", nothing)))
end

function _resonator_flux(r::Reading)
    d = _plotdata(r, ("flux_bias", "center_full_freq", "good"))
    d["center"] = get(r.meta, "sweet_spot_flux", nothing)
    return d
end

"""
Which points of a sweep of fringe frequencies can be trusted. A fringe frequency
is a magnitude and is sampled: past 0 or past the Nyquist limit it folds back,
and its own fit does not show it. The walk goes from the point nearest to
`x = 0` outwards, and ends where the value is within one resolution of a limit,
or where its mirror image in a limit continues the two points before it better
than the value itself. Everything further out is left out too.
"""
function _unfolded(x, f, resolution, nyquist)
    ok = falses(length(f))
    order = sortperm(x)
    start = argmin(abs.(x[order]))
    for side in (start:length(order), start:-1:1)
        before = Float64[]
        for k in side
            i = order[k]
            v = f[i]
            _number(v) || continue                          # not fitted: say nothing, walk on
            resolution < v < nyquist - resolution || break
            line = isempty(before) ? v : length(before) == 1 ? before[end] : 2before[end] - before[end-1]
            min(abs(-v - line), abs(2nyquist - v - line)) < abs(v - line) && break
            ok[i] = true
            push!(before, v)
        end
    end
    return ok
end

# ZZ against the coupler, from two Ramsey fringes per point.
function _zz_ramsey(r::Reading)
    t = sort!(Float64.(_plotdata(r, ("time",))["time"]))
    length(t) > 1 || refuse("a single idle time")
    res, nyquist = get(r.meta, "resolution_hz", nothing), 1 / (2 * maximum(diff(t)))
    _number(res) || refuse("no frequency resolution")
    x = Float64.(r.meta["flux"])
    ok = _unfolded(x, r.meta["f0"], res, nyquist) .& _unfolded(x, r.meta["f1"], res, nyquist)
    why = "a fringe is missing, or may have folded at 0 or at the Nyquist limit " *
          "($(round(nyquist / 1e6; digits = 2)) MHz)"
    any(ok) || refuse("no usable point: " * why)
    d = merge(Dict{String,Any}(r.meta), Dict{String,Any}("unfolded" => ok))
    all(ok) || (d["left_out"] = "$(count(!, ok)) of $(length(ok)) points left out: " * why)
    return d
end

"""
The importer of each scqat estimator (by estimator name). An estimator that is
not here is not imported. Quick-look model parameters (Ec, Ej, d, g fitted with
approximate formulas) are left out on purpose.
"""
const IMPORTERS = Dict{String,Importer}(
    "qubit_relaxation" => Importer([
        Scalar(:T1, :element, "t1", "t1_stderr", "s")], _succeeded),
    "qubit_echo" => Importer([
        Scalar(:T2echo, :element, "t2_echo", "t2_echo_stderr", "s")], _succeeded),
    "qubit_spectroscopy" => Importer([
        Scalar(:f01, :element, "full_freq", "detuning_err", "Hz")], _one_peak),
    "ramsey" => Importer([
        Scalar(:f01, :element, "f_01_hz", nothing, "Hz")], _ramsey),
    "qubit_spectroscopy_ladder" => Importer([
        Scalar(:f12, :element, "f12_hz", "f12_err_hz", "Hz")], _ladder),
    "resonator_spectroscopy" => Importer([
        Scalar(:f_r, :resonator, "full_freq", "detuning_err", "Hz"),
        Scalar(:kappa, :resonator, "fwhm", "fwhm_err", "Hz")], _dress0),
    "readout_freq_fidelity" => Importer([
        Scalar(:chi, :readout, "chi", nothing, "Hz"),
        Scalar(:f_r, :resonator, "full_freq_dress0", nothing, "Hz"),
        Scalar(:kappa, :resonator, "fwhm_dress0", nothing, "Hz")], _dressed_pair),
    "pair_coupler_spectroscopy_zz" => Importer([
        Scalar(:f01, :coupler, "f_c_hz", "f_c_stderr_hz", "Hz"),
        Scalar(:alpha, :coupler, "alpha_hz", "alpha_stderr_hz", "Hz")], _succeeded),
    "qubit_flux_arch" => Importer([
        Points(:f01, :element, "sel_flux", "sel_freq_hz", "scatter_hz", "sel_used", "Hz", "center")], _arch),
    "qubit_ramsey_flux_pulse" => Importer([
        Points(:f01, :element, "flux_bias", "f01_hz", "delta_f_stderr_hz", "valid", "Hz", "center")], _ramsey_flux),
    "resonator_spectroscopy_flux" => Importer([
        Points(:f_r, :resonator, "flux_bias", "center_full_freq", nothing, "good", "Hz", "center")], _resonator_flux),
    "zz_ramsey" => Importer([
        Points(:zz, :pair, "flux", "zz", "zz_stderr", "unfolded", "Hz", "center")], _zz_ramsey),
)

"""
Where the swept flux axis of an experiment starts: `:absolute` (the line's
voltage) or `:from_idle` (a pulse on top of the idle bias). Every import also
checks this against the sweet spot that the run itself reports.
"""
const FLUX_AXIS = Dict{String,Symbol}(
    "qubit_spectroscopy_flux"       => :absolute,
    "resonator_spectroscopy_flux"   => :absolute,
    "qubit_spectroscopy_flux_pulse" => :from_idle,
    "qubit_ramsey_flux_pulse"       => :from_idle,
    "pair_zz_ramsey_coupler"        => :from_idle,
)

"""
Whether a backend sweeps the own lines of several targets at the same time
(`true`) or measures the targets one after another, the other lines at idle
(`false`). Read from the probes of the experiments in `FLUX_AXIS` (scqo-qm:
one multiplexed batch; scqo-qblox and scqo-q1asm: one target after the other).
"""
const SWEEPS_TOGETHER = Dict{String,Bool}("qm" => true, "qblox" => false, "q1asm" => false)

"""
The drivers whose flux pulses once left the module 1/sqrt(2) smaller than the run
says (a modulated sequencer; the standing bias is not modulated): backend =>
(package, its version when that was corrected). Every later version is corrected.
The version itself was run both ways, so there the time decides.
"""
const PULSES_CORRECTED = Dict{String,Tuple{String,VersionNumber}}(
    "qblox" => ("scqo-qblox", v"7.4.0"), "q1asm" => ("scqo-q1asm", v"0.1.0"))
"""UTC: no run started before this had the correction."""
const FIRST_CORRECTED_RUN = DateTime(2026, 12, 28, 5, 10)
"""UTC: before this scqo-qblox held no standing bias; the probe played it as a pulse, on its own line only."""
const QBLOX_HOLDS_BIAS = DateTime(2026, 12, 26, 14, 37)

# ---------------------------------------------------------------------------
# Reading a run
# ---------------------------------------------------------------------------

"""Something in a run that is not imported, and why."""
struct Skipped
    target::String
    estimator::String
    observable::Union{Symbol,Nothing}  # nothing: the whole estimator output
    reason::String
end

"""
    RunImport

The records of one run, one group per estimator, and what was skipped.
Nothing is written until `import_records!(tw, imp)`.
"""
struct RunImport
    run::String
    experiment::String
    cooldown::String
    files::Vector{Tuple{String,Dict{String,Any},Vector{Record}}}   # name, [source], records
    skipped::Vector{Skipped}
end

Records.filter_records(imp::RunImport; kwargs...) =
    filter_records(reduce(vcat, (f[3] for f in imp.files); init = Record[]); kwargs...)

_json(path) = JSON.parse(read(path, String))

function _required(dir, name)
    p = joinpath(dir, name)
    isfile(p) || throw(ArgumentError("$dir is not a run folder: no $name"))
    return _json(p)
end

"""The idle bias (V) of every flux line of the twin, from the run's device snapshot."""
function _idle(names::ScqoNames, snapshot)
    out = Dict{Symbol,Float64}()
    for (line, aliases) in names.flux_lines
        found = Float64[]
        for a in aliases
            t = get(snapshot, a, nothing)
            t isa AbstractDict || continue
            for k in ("idle_flux", "idle_flux_v")
                _number(get(t, k, nothing)) && push!(found, t[k])
            end
        end
        isempty(found) && throw(ArgumentError(
            "the run's device snapshot has no idle bias for flux line $line (looked for $(join(aliases, ", ")))"))
        all(==(found[1]), found) || throw(ArgumentError(
            "the run's device snapshot gives flux line $line several idle biases: $(join(found, ", "))"))
        out[line] = found[1]
    end
    return out
end

function _target(names::ScqoNames, role::Symbol, t::AbstractString)
    pick(table, what) = haskey(table, t) ? table[t] : refuse("scqo.toml has no $what for $t")
    role == :element && return [pick(names.elements, "element")]
    role == :resonator && return [pick(names.resonators, "resonator")]
    role == :coupler && return [pick(names.couplers, "coupler")]
    role == :readout && return [pick(names.elements, "element"), pick(names.resonators, "resonator")]
    role == :pair && return _members(names, t)
    error("unknown role $role")
end

"""The two transmons of an SCQO pair, whose name is its members' names joined by `_`."""
function _members(names::ScqoNames, pair::AbstractString)
    known(x) = haskey(names.elements, x)
    cut = [(pair[1:prevind(pair, i)], pair[nextind(pair, i):end]) for i in findall('_', pair)]
    hits = [(a, b) for (a, b) in cut if known(a) && known(b)]
    length(hits) == 1 || refuse("$pair is not two names of scqo.toml's [elements] joined by _")
    return [names.elements[only(hits)[1]], names.elements[only(hits)[2]]]
end

function _line(names::ScqoNames, name)
    for (line, aliases) in names.flux_lines
        name in aliases && return line
    end
    return nothing
end

"""
The flux lines that moved while target `t` was measured; the first is the one it
is measured against. Without a named line (`flux_component`) every target sweeps
its own, over the same values: at the same time or one after another, depending
on the backend (`SWEEPS_TOGETHER`). A target whose line is not in the twin is
left out, like any other line outside the model.
"""
function _swept_lines(names::ScqoNames, t, params, targets, backend)
    c = get(params, "flux_component", nothing)
    name = c === nothing ? t : c
    own = _line(names, name)
    own === nothing && refuse("scqo.toml lists no flux line called $name" *
        (c === nothing ? " (a sweep of a target's own line is looked up by the target's name)" : ""))
    c === nothing || return [own]
    others = Symbol[l for l in (_line(names, x) for x in targets if x != t) if l !== nothing && l != own]
    isempty(others) && return [own]
    haskey(SWEEPS_TOGETHER, backend) || refuse("several targets sweep their own lines, and whether backend " *
        "$backend does that at the same time is not known")
    return SWEEPS_TOGETHER[backend] ? unique([own; others]) : [own]
end

"""Check the swept axis against the sweet spot that the run itself reports."""
function _check_axis(line, experiment, fit, center, idle)
    haskey(FLUX_AXIS, experiment) || refuse("the flux axis of experiment $experiment is not known")
    origin = FLUX_AXIS[experiment] == :absolute ? 0.0 : idle[line]
    stated = get(fit, "flux_offset", get(fit, "v_offset_v", nothing))
    if _number(stated) && _number(center) && abs(origin + center - stated) > 1e-6
        refuse("the run puts the sweet spot at $stated V, the swept axis at $(origin + center) V: " *
               "the axis is not what $experiment normally uses")
    end
    return nothing
end

"""UTC of an ISO time with its offset (`2026-12-28T13:11:00.1+08:00`), or `nothing`."""
function _utc(s)
    m = match(r"^(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d)(?:\.\d+)?(?:Z|([+-])(\d\d):(\d\d))$", s)
    m === nothing && return nothing
    m[2] === nothing && return DateTime(m[1])
    shift = Hour(parse(Int, m[3])) + Minute(parse(Int, m[4]))
    return m[2] == "+" ? DateTime(m[1]) - shift : DateTime(m[1]) + shift
end

"""
Volts at the output per volt of flux pulse as the run states it: 1, or 1/sqrt(2)
for the runs of `PULSES_CORRECTED` from before the correction. `told` settles the
runs that neither version nor time can place: `:output` (corrected) or `:asked`.
"""
function _pulse_scale(backend, versions, started, told)
    haskey(PULSES_CORRECTED, backend) || return 1.0
    package, last_mixed = PULSES_CORRECTED[backend]
    version = tryparse(VersionNumber, string(get(versions, package, "")))
    t = _utc(started)
    (version === nothing || t === nothing) && refuse("the run does not record the version of $package and its time, " *
        "which say what its flux pulses were")
    backend == "qblox" && t < QBLOX_HOLDS_BIAS && refuse("$package held no standing bias yet: the lines were not at " *
        "the idle bias the run records")
    known = version > last_mixed ? :output : t < FIRST_CORRECTED_RUN ? :asked : nothing
    known === nothing && told === nothing && refuse("$package $version was run with and without the correction of its flux " *
        "pulses; say which with pulse_volts = :output (corrected) or :asked (1/sqrt(2) of it left the module)")
    known !== nothing && told !== nothing && told != known && refuse("pulse_volts = :$told, but this run is " *
        (known == :output ? "from after" : "from before") * " the correction")
    return something(known, told) == :output ? 1.0 : 1 / sqrt(2)
end

"""sigma in the canonical unit: the estimator's, else the one the caller assigned."""
function _sigma(obs, raw, unit, assigned, used)
    kind = OBSERVABLE_KIND[obs]
    _number(raw) && raw > 0 && return to_canonical(raw, unit, kind)
    haskey(assigned, obs) || refuse("scqat gives no sigma; assign one with `sigma = Dict(\"$obs\" => ...)`")
    used[String(obs)] = assigned[obs]
    return assigned[obs]
end

function _records(row::Scalar, data, t, ctx)
    target = _target(ctx.names, row.target, t)
    v = get(data, row.value, nothing)
    _number(v) || refuse("no value ($(row.value))")
    s = _sigma(row.observable, row.sigma === nothing ? nothing : get(data, row.sigma, nothing),
               row.unit, ctx.assigned, ctx.used)
    kind = OBSERVABLE_KIND[row.observable]
    op = OpPoint(Dict{Symbol,Any}(ctx.idle))
    return [Record(row.observable, target, op, to_canonical(v, row.unit, kind), s, ctx.cooldown, Dict{String,Any}())]
end

function _records(row::Points, data, t, ctx)
    target = _target(ctx.names, row.target, t)
    lines = _swept_lines(ctx.names, t, ctx.params, ctx.targets, ctx.backend)
    _check_axis(lines[1], ctx.experiment, ctx.fit, get(data, row.center, nothing), ctx.idle)
    x, y, use = data[row.flux], data[row.value], data[row.use]
    e = row.sigma === nothing ? fill(nothing, length(x)) : data[row.sigma]
    length(x) == length(y) == length(use) == length(e) || refuse("the point arrays differ in length")
    scale = _pulse_scale(ctx.backend, ctx.versions, ctx.started, ctx.pulse_volts)
    scale == 1 || (ctx.converted[] = scale)
    kind = OBSERVABLE_KIND[row.observable]
    out = Record[]
    for i in eachindex(x)
        (use[i] == true && _number(x[i]) && _number(y[i])) || continue
        s = _sigma(row.observable, e[i], row.unit, ctx.assigned, ctx.used)
        # the same sweep on every swept line, each from its own origin. An absolute axis on
        # Qblox is played as a pulse from the idle bias too, so that part is what is scaled.
        swept = Dict{Symbol,Any}(l => begin
            pulse = FLUX_AXIS[ctx.experiment] == :absolute ? x[i] - ctx.idle[l] : x[i]
            scale == 1 && FLUX_AXIS[ctx.experiment] == :absolute ? x[i] : ctx.idle[l] + scale * pulse
        end for l in lines)
        op = OpPoint(merge(Dict{Symbol,Any}(ctx.idle), swept))
        push!(out, Record(row.observable, target, op, to_canonical(y[i], row.unit, kind), s,
                          ctx.cooldown, Dict{String,Any}()))
    end
    isempty(out) && refuse("no usable point")
    return out
end

"""
    read_run(tw, dir; sigma = Dict(), pulse_volts = nothing, names = read_names(tw)) -> RunImport

Read one SCQO run folder. `sigma` assigns an uncertainty (canonical unit: GHz,
ns) to observables for which scqat gives none, e.g. `Dict("chi" => 5e-5)`; it
never replaces a sigma that scqat does give, and is noted in the record file.

Voltages in records are volts at the output. Qblox runs from before 2026-12-28
played their flux pulses 1/sqrt(2) smaller than they say; these are converted, and
the record file says so (`pulse_scale`). `pulse_volts` is needed only for a run
that cannot be placed before or after that correction (see `PULSES_CORRECTED`).

Throws when the run as a whole cannot be placed (another device, no cooldown,
no idle bias for a flux line); everything smaller is skipped with a reason.
"""
function read_run(tw::Twin, dir::AbstractString; sigma::AbstractDict = Dict{String,Float64}(),
                  pulse_volts::Union{Symbol,Nothing} = nothing, names::ScqoNames = read_names(tw))
    pulse_volts in (nothing, :output, :asked) ||
        throw(ArgumentError("pulse_volts must be :output or :asked, got :$pulse_volts"))
    assigned = Dict{Symbol,Float64}()
    for (k, v) in sigma
        haskey(OBSERVABLE_KIND, Symbol(k)) || throw(ArgumentError("sigma: unknown observable $k"))
        _number(v) && v > 0 || throw(ArgumentError("sigma for $k must be a number > 0, got $(repr(v))"))
        assigned[Symbol(k)] = v
    end

    rec = _required(dir, "record.json")
    get(rec, "device", nothing) == names.device || throw(ArgumentError(
        "$dir is a run of $(get(rec, "device", nothing)), the twin is of $(names.device)"))
    cooldown = get(rec, "cooldown", nothing)
    cooldown isa AbstractString && !isempty(cooldown) ||
        throw(ArgumentError("$dir: record.json has no cooldown"))
    run, experiment = String(rec["run_id"]), String(rec["experiment"])
    params = _required(dir, "parameters.json")
    fits = something(get(_required(dir, "result.json"), "fit", nothing), Dict{String,Any}())
    idle = _idle(names, _required(dir, "device_before.json"))
    outcomes = something(get(rec, "outcomes", nothing), Dict{String,Any}())
    versions = something(get(rec, "versions", nothing), Dict{String,Any}())
    scqat = get(versions, "scqat", "unknown")
    started = String(something(get(rec, "started_at", nothing), ""))

    skipped = Skipped[]
    found = Dict{String,Vector{Record}}()
    inputs = Dict{String,Vector{Dict{String,Any}}}()
    used = Dict{String,Dict{String,Any}}()
    scaled = Dict{String,Float64}()
    root = joinpath(dir, "analysis")
    for t in (isdir(root) ? sort!(filter(x -> isdir(joinpath(root, x)), readdir(root))) : String[])
        for file in sort!(filter(endswith("_metadata.json"), readdir(joinpath(root, t))))
            est = String(chopsuffix(file, "_metadata.json"))
            skip(reason, obs = nothing) = push!(skipped, Skipped(t, est, obs, reason))
            haskey(IMPORTERS, est) || (skip("no importer for this estimator"); continue)
            get(outcomes, t, nothing) == "successful" ||
                (skip("the run's outcome for $t is $(get(outcomes, t, "missing"))"); continue)
            path = joinpath(root, t, file)
            fit = something(get(fits, t, nothing), Dict{String,Any}())
            reading = Reading(_json(path), joinpath(root, t, est * "_plotdata.nc"), fit, params)
            imp = IMPORTERS[est]
            data = try
                imp.prepare(reading)
            catch err
                err isa Refuse || rethrow()
                skip(err.reason)
                continue
            end
            ctx = (; names, idle, params, experiment, fit, cooldown = String(cooldown), assigned,
                   used = get!(used, est, Dict{String,Any}()), versions, started, pulse_volts, converted = Ref(1.0),
                   targets = String.(get(rec, "targets", [t])),
                   backend = something(get(rec, "backend", nothing), "(not recorded)"))
            n = 0
            for row in imp.rows
                try
                    rs = _records(row, data, t, ctx)
                    append!(get!(found, est, Record[]), rs)
                    n += length(rs)
                    ctx.converted[] == 1 || (scaled[est] = ctx.converted[])
                    haskey(data, "left_out") && skip(data["left_out"], row.observable)
                catch err
                    err isa Refuse || rethrow()
                    skip(err.reason, row.observable)
                end
            end
            if n > 0
                push!(get!(inputs, est, Dict{String,Any}[]), Dict{String,Any}(
                    "path" => "analysis/$t/$file", "sha256" => bytes2hex(open(sha256, path))))
            end
        end
    end

    files = Tuple{String,Dict{String,Any},Vector{Record}}[]
    for est in sort!(collect(keys(found)))
        source = Dict{String,Any}(
            "estimator" => est, "run" => run, "experiment" => experiment, "device" => names.device,
            "cooldown" => String(cooldown), "time" => started,
            "scqat" => String(scqat), "inputs" => inputs[est])
        isempty(used[est]) || (source["assigned_sigma"] = used[est])
        haskey(scaled, est) && (source["pulse_scale"] = scaled[est])
        push!(files, ("$(run)_$(est)", source, found[est]))
    end
    return RunImport(run, experiment, String(cooldown), files, skipped)
end

"""
    import_records!(tw, imp::RunImport) -> paths

Write the records of a run, one file per estimator. Refuses, before writing
anything, when one of them was imported already.
"""
function import_records!(tw::Twin, imp::RunImport)
    isempty(imp.files) && throw(ArgumentError("run $(imp.run) has nothing to import"))
    for (name, _, _) in imp.files
        isfile(joinpath(tw.root, "records", name * ".toml")) && throw(ArgumentError(
            "run $(imp.run) was imported already ($name.toml); record files are never overwritten"))
    end
    return [import_records!(tw, name, source, recs) for (name, source, recs) in imp.files]
end

function Base.show(io::IO, ::MIME"text/plain", imp::RunImport)
    println(io, "Run ", imp.run, " (", imp.cooldown, "), not written yet")
    isempty(imp.files) && println(io, "  nothing to import")
    for (name, source, recs) in imp.files
        println(io, "  ", source["estimator"], ":")
        for key in unique([(r.observable, r.target) for r in recs])
            rs = [r for r in recs if (r.observable, r.target) == key]
            unit = CANONICAL_UNIT[OBSERVABLE_KIND[key[1]]]
            head = "    $(key[1]) $(join(key[2], ",")): "
            if length(rs) == 1
                println(io, head, rs[1].value, " +- ", round(rs[1].sigma; sigdigits = 2), " ", unit)
            else
                lo, hi = extrema(r.value for r in rs)
                println(io, head, length(rs), " points, ", round(lo; digits = 6), " to ", round(hi; digits = 6),
                        " ", unit, ", sigma ", round(minimum(r.sigma for r in rs); sigdigits = 2), " to ",
                        round(maximum(r.sigma for r in rs); sigdigits = 2))
            end
        end
        haskey(source, "assigned_sigma") &&
            println(io, "    sigma assigned by you: ", join(sort!(collect(keys(source["assigned_sigma"]))), ", "))
        haskey(source, "pulse_scale") &&
            println(io, "    flux pulses converted to volts at the output: x ", round(source["pulse_scale"]; digits = 5))
    end
    isempty(imp.skipped) || println(io, "  skipped:")
    for s in imp.skipped
        println(io, "    ", s.target, " ", s.estimator, s.observable === nothing ? "" : " $(s.observable)", ": ", s.reason)
    end
end

Base.show(io::IO, imp::RunImport) = print(io, "RunImport(", imp.run, ", ",
    sum(length(f[3]) for f in imp.files; init = 0), " records, ", length(imp.skipped), " skipped)")

end # module Importers
