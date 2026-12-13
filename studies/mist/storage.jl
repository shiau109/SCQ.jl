# Files of the MIST study. Paths, and the writers and readers of its four kinds of HDF5 file.
#
#   output/grid/floquet.h5                         one Floquet basis for all ng
#   output/grid/evolution/i003_j005_<label>.h5     the states of one sweep point
#   output/grid/populations/summary.h5             populations of the whole grid
#   output/list/point_001_<label>/{floquet,evolution,populations}.h5
#
# Frequencies are stored in cyclic GHz, with a `unit` attribute. Files written before 2026-12-13
# (attribute omega_d, angular frequencies in rad/ns) are still readable: the readers convert them.

module MISTStorage

using Printf, HDF5, SCQ

export level_of, grid_paths, point_paths, grid_point_path, write_floquet, read_floquet, write_evolution,
       read_evolution, write_populations, read_populations, write_summary, read_summary, references_in

# ---------------------------------------------------------------------------
# Names and paths
# ---------------------------------------------------------------------------

"""A number as a file-name token: 0.25 -> "2p5000em01", -0.13 -> "m1p3000em01"."""
token(x) = replace(@sprintf("%.4e", x), "e+" => "ep", "e-" => "em", "-" => "m", "." => "p")

"""The second sweep axis of a point: `:eps` (drive rate, GHz) or `:photons`."""
level_of(p) = hasproperty(p, :photons) ? :photons : :eps

label(p) = "ng_$(token(p.ng))_$(level_of(p))_$(token(getproperty(p, level_of(p))))"

grid_paths(out) = (root = joinpath(out, "grid"), floquet = joinpath(out, "grid", "floquet.h5"),
                   summary = joinpath(out, "grid", "populations", "summary.h5"))

grid_point_path(out, p) = joinpath(out, "grid", "evolution",
    "i$(lpad(p.ng_idx, 3, '0'))_j$(lpad(p.level_idx, 3, '0'))_$(label(p)).h5")

function point_paths(out, p)
    root = joinpath(out, "list", "point_$(lpad(p.point_idx, 3, '0'))_$(label(p))")
    return (; root, floquet = joinpath(root, "floquet.h5"), evolution = joinpath(root, "evolution.h5"),
            populations = joinpath(root, "populations.h5"), plots = joinpath(root, "plots"))
end

# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------

function _create(write, path, prov, hash, attrs)
    mkpath(dirname(path))
    h5open(path, "w") do f
        a = attributes(f)
        for k in fieldnames(Provenance)
            a[string(k)] = getfield(prov, k)
        end
        a["params_hash"] = hash
        for (k, v) in attrs
            a[string(k)] = v
        end
        write(f)
    end
    return path
end

_put(f, name, x, unit = "") = (f[name] = x; attributes(f[name])["unit"] = unit; nothing)

_point_attrs(p, f_d) = [k => getproperty(p, k) for k in propertynames(p)] ∪ [:f_drive => f_d]

"""
`per_ng`: a vector of `(ng, basis::FloquetBasis, labels::Dict(reference => matrix))`, all on the
same amplitudes.
"""
function write_floquet(path, prov, hash, per_ng)
    b = first(per_ng).basis
    return _create(path, prov, hash, [:f_drive => b.f_d, :schema => "mist-floquet-v4"]) do f
        _put(f, "charge_amp_grid", b.amps, "GHz")
        for (i, e) in enumerate(per_ng)
            g = create_group(f, "ng_" * lpad(i, 3, '0'))
            attributes(g)["ng"] = e.ng
            _put(g, "raw_eigenvals", e.basis.quasi, "GHz")          # amplitude x mode
            _put(g, "raw_modes", e.basis.modes)                     # amplitude x mode x level
            for (ref, l) in e.labels
                _put(create_group(create_group_once(g, "labels"), ref), "labels", l)
            end
        end
    end
end

create_group_once(g, name) = haskey(g, name) ? g[name] : create_group(g, name)

"""`states[s+1]`: time x level for the qubit prepared in |s>; `alpha` likewise."""
function write_evolution(path, prov, hash, p, f_d, t, states, alpha)
    return _create(path, prov, hash, _point_attrs(p, f_d) ∪ [:schema => "mist-evolution-v2"]) do f
        _put(f, "times", t, "ns")
        for s in 0:1
            g = create_group(f, "init_0$s")
            _put(g, "states", states[s+1])
            _put(g, "alpha", alpha[s+1])
            _put(g, "n_bar", abs2.(alpha[s+1]))
        end
    end
end

"""`pops[s+1][reference]`: time x mode."""
function write_populations(path, prov, hash, p, f_d, t, pops, n_bar)
    return _create(path, prov, hash, _point_attrs(p, f_d) ∪ [:schema => "mist-populations-v3"]) do f
        _put(f, "times", t, "ns")
        for s in 0:1
            g = create_group(f, "init_0$s")
            _put(g, "n_bar", n_bar[s+1])
            for (ref, x) in pops[s+1]
                _put(create_group(g, ref), "floquet_pops", x)
            end
        end
    end
end

"""`pops[s+1][reference]`: ng x level x time x mode; `n_bar[s+1]`: ng x level x time."""
function write_summary(path, prov, hash, f_d, ng, level, level_axis, t, pops, n_bar)
    return _create(path, prov, hash, [:f_drive => f_d, :schema => "mist-grid-summary-v3"]) do f
        _put(f, "ng_axis", ng)
        _put(f, "$(level)_axis", level_axis, level == :eps ? "GHz" : "")
        _put(f, "times", t, "ns")
        for s in 0:1
            g = create_group(f, "init_0$s")
            _put(g, "n_bar", n_bar[s+1])
            for (ref, x) in pops[s+1]
                _put(create_group(g, ref), "pops", x)
            end
        end
    end
end

# ---------------------------------------------------------------------------
# Reading (files of both generations)
# ---------------------------------------------------------------------------

_old(f) = haskey(attributes(f), "omega_d") || haskey(attributes(f), "transmission_amp") || haskey(attributes(f), "n_g") ||
          haskey(f, "n_g_axis")
_attr(x, k) = read(attributes(x)[k])
_f_drive(f) = haskey(attributes(f), "f_drive") ? _attr(f, "f_drive") :
              haskey(attributes(f), "omega_d") ? _attr(f, "omega_d") / 2pi : NaN

function _point(f)
    a = attributes(f)
    ng = _attr(f, _old(f) ? "n_g" : "ng")
    haskey(a, "photons") && return (; ng, photons = _attr(f, "photons"))
    haskey(a, "n_photon") && return (; ng, photons = _attr(f, "n_photon"))
    return (; ng, eps = haskey(a, "eps") ? _attr(f, "eps") : _attr(f, "transmission_amp") / 2pi)
end

"""`(f_drive, per_ng)`; each entry is `(ng, basis::FloquetBasis, labels)`."""
function read_floquet(path)
    return h5open(path, "r") do f
        scale = _old(f) ? 1 / 2pi : 1.0
        f_d, amps = _f_drive(f), read(f["charge_amp_grid"]) .* scale
        per_ng = [(ng = _attr(f[k], _old(f) ? "n_g" : "ng"),
                   basis = FloquetBasis(f_d, amps, read(f[k]["raw_eigenvals"]) .* scale, read(f[k]["raw_modes"])),
                   labels = Dict{String,Matrix{Int}}(r => read(f[k]["labels"][r]["labels"]) for r in keys(f[k]["labels"])))
                  for k in sort!(filter(startswith("ng_"), keys(f))) if f[k] isa HDF5.Group]
        (; f_drive = f_d, per_ng)
    end
end

"""`(point, f_drive, times, states, alpha)`; the last two indexed by the prepared state + 1."""
function read_evolution(path)
    return h5open(path, "r") do f
        alpha = _old(f) ? [complex.(read(f["alpha_$(x)_re"]), read(f["alpha_$(x)_im"])) for x in ("g", "e")] :
                          [read(f["init_0$s"]["alpha"]) for s in 0:1]
        (; point = _point(f), f_drive = _f_drive(f), times = read(f["times"]),
         states = [read(f["init_0$s"]["states"]) for s in 0:1], alpha)
    end
end

"""`(point, times, n_bar, pops)`; `pops[s+1][reference]` is time x mode."""
function read_populations(path)
    return h5open(path, "r") do f
        refs(g) = filter(!=("n_bar"), keys(g))
        (; point = _point(f), times = read(f["times"]),
         n_bar = _old(f) ? [read(f["n_bar_g"]), read(f["n_bar_e"])] : [read(f["init_0$s"]["n_bar"]) for s in 0:1],
         pops = [Dict{String,Matrix{Float64}}(r => read(f["init_0$s"][r]["floquet_pops"]) for r in refs(f["init_0$s"])) for s in 0:1])
    end
end

"""`(f_drive, ng, level, level_axis, times, n_bar, pops)`; `pops[s+1][reference]` is ng x level x time x mode."""
function read_summary(path)
    return h5open(path, "r") do f
        photons = haskey(f, "photons_axis") || haskey(f, "n_photon_axis")
        axis = haskey(f, "photons_axis") ? read(f["photons_axis"]) : haskey(f, "n_photon_axis") ? read(f["n_photon_axis"]) :
               haskey(f, "eps_axis") ? read(f["eps_axis"]) : read(f["transmission_amp_axis"]) ./ 2pi
        (; f_drive = _f_drive(f), ng = read(f[haskey(f, "ng_axis") ? "ng_axis" : "n_g_axis"]),
         level = photons ? :photons : :eps, level_axis = axis, times = read(f["times"]),
         n_bar = [read(f["init_0$s"]["n_bar"]) for s in 0:1],
         pops = [Dict{String,Array{Float64,4}}(r => read(f["init_0$s"][r]["pops"]) for r in keys(f["init_0$s"]) if r != "n_bar") for s in 0:1])
    end
end

"""The projection references a file holds."""
function references_in(path)
    return h5open(path, "r") do f
        k = first(filter(x -> startswith(x, "ng_0") || startswith(x, "init_"), keys(f)))
        sort!(startswith(k, "ng_") ? collect(keys(f[k]["labels"])) : filter(x -> f[k][x] isa HDF5.Group, keys(f[k])))
    end
end

end # module MISTStorage
