module MISTStorage

    using Printf, SHA, TOML, Dates
    using HDF5

    export format_param, point_label
    export device_root, task_root, task_paths, point_paths, grid_point_h5
    export params_hash, write_meta, read_meta
    export overwrite_preflight!, OverwriteDecision
    # PR-3a: HDF5 payload I/O
    export write_floquet, read_floquet
    export write_evolution, read_evolution
    export write_populations, read_populations
    export write_grid_summary, read_grid_summary

    # ═══════════════════════════════════════════════════════════════════════
    # Filename-safe parameter formatting
    # ═══════════════════════════════════════════════════════════════════════
    #
    # Rules (from project conventions):
    #   - No '+', '=', or '.' in any path component.
    #   - Use 'p' for the decimal point, 'm' for a leading minus sign,
    #     'ep' / 'em' for the sign of the exponent.
    #
    # Examples (digits = 4):
    #     0.25   -> "2p5000em01"
    #     0.0    -> "0p0000ep00"
    #    -0.13   -> "m1p3000em01"
    #     1e3    -> "1p0000ep03"

    """
        format_param(x; digits = 4) -> String

    Encode a real number into a filename-safe token. The result contains only
    `[0-9a-z]` (specifically: digits, `p`, `m`, `e`).
    """
    function format_param(x::Real; digits::Int = 4)
        s = @sprintf("%.*e", digits, float(x))         # e.g. "2.5000e-01"
        s = replace(s, "e+" => "ep")
        s = replace(s, "e-" => "em")
        if startswith(s, "-")
            s = "m" * s[2:end]
        end
        s = replace(s, "." => "p")
        return s
    end

    """
        point_label(; n_g, transmission_amp, digits = 4) -> String

    Filename-safe label for a single sweep point.

        n_g = 0.25, amp = 0.03  ->  "ng_2p5000em01_amp_3p0000em02"
    """
    function point_label(; n_g::Real, transmission_amp::Real, digits::Int = 4)
        return "ng_$(format_param(n_g; digits))_amp_$(format_param(transmission_amp; digits))"
    end

    # ═══════════════════════════════════════════════════════════════════════
    # Project-folder layout
    # ═══════════════════════════════════════════════════════════════════════
    #
    #  data_root/
    #    <device_name>/
    #      device.toml                     <- one snapshot per device
    #      <task_name>/
    #        task.toml
    #        meta.json
    #        floquet.h5
    #        grid/                          (only when sweep.mode = "grid")
    #          evolution/
    #            i003_j005_<point_label>.h5
    #          populations/
    #            summary.h5
    #        list/                          (only when sweep.mode = "list")
    #          point_001_<point_label>/
    #            evolution.h5
    #            populations.h5
    #            plots/

    """
        device_root(data_root, device_name) -> String

    Path of the device-level folder. `device.toml` lives directly inside.
    """
    device_root(data_root::AbstractString, device_name::AbstractString) =
        joinpath(data_root, device_name)

    """
        task_root(data_root, device_name, task_name) -> String
    """
    task_root(data_root::AbstractString, device_name::AbstractString,
              task_name::AbstractString) =
        joinpath(data_root, device_name, task_name)

    """
        task_paths(data_root, device_name, task_name) -> NamedTuple

    Resolve every well-known path under a task folder. None of these are
    created on disk; use `mkpath` on the ones you actually write to.

    Fields:

      device_root, task_root          - parent + task folder
      device_toml, task_toml, meta    - snapshot files
      floquet_h5                      - single floquet-basis artifact (grid mode)
      grid_root, grid_evolution_dir,
        grid_populations_dir,
        grid_summary_h5               - grid-mode subtree
      list_root                       - list-mode subtree (per-point dirs are
                                        resolved by `point_paths`)
    """
    function task_paths(data_root::AbstractString, device_name::AbstractString,
                        task_name::AbstractString)
        droot = device_root(data_root, device_name)
        troot = task_root(data_root, device_name, task_name)
        return (
            device_root           = droot,
            task_root             = troot,
            device_toml           = joinpath(droot, "device.toml"),
            task_toml             = joinpath(troot, "task.toml"),
            meta                  = joinpath(troot, "meta.json"),
            floquet_h5            = joinpath(troot, "floquet.h5"),
            grid_root             = joinpath(troot, "grid"),
            grid_evolution_dir    = joinpath(troot, "grid", "evolution"),
            grid_populations_dir  = joinpath(troot, "grid", "populations"),
            grid_summary_h5       = joinpath(troot, "grid", "populations", "summary.h5"),
            list_root             = joinpath(troot, "list"),
        )
    end

    """
        grid_point_h5(paths, point) -> String

    File path for one grid-mode evolution artifact. `point` is one of the
    NamedTuples returned by `expand_sweep` in grid mode (must carry
    `ng_idx`, `amp_idx`, `n_g`, `transmission_amp`).
    """
    function grid_point_h5(paths, point)
        i = lpad(point.ng_idx, 3, '0')
        j = lpad(point.amp_idx, 3, '0')
        lbl = point_label(; n_g = point.n_g, transmission_amp = point.transmission_amp)
        return joinpath(paths.grid_evolution_dir, "i$(i)_j$(j)_$(lbl).h5")
    end

    """
        point_paths(paths, point) -> NamedTuple

    Per-point directory layout for list mode. `point` must carry
    `point_idx`, `n_g`, `transmission_amp`.
    """
    function point_paths(paths, point)
        idx = lpad(point.point_idx, 3, '0')
        lbl = point_label(; n_g = point.n_g, transmission_amp = point.transmission_amp)
        root = joinpath(paths.list_root, "point_$(idx)_$(lbl)")
        return (
            point_root  = root,
            evolution   = joinpath(root, "evolution.h5"),
            populations = joinpath(root, "populations.h5"),
            floquet     = joinpath(root, "floquet.h5"),
            plots_dir   = joinpath(root, "plots"),
        )
    end

    # ═══════════════════════════════════════════════════════════════════════
    # Stable parameter hashing (cache validation)
    # ═══════════════════════════════════════════════════════════════════════

    """
        params_hash(args...) -> String

    Stable 16-hex-character SHA-256 prefix derived from the canonical TOML
    serialization of `args`. Use it as the `params_hash` HDF5 attribute on
    artifacts; on rerun, compare with the value computed from the current
    config to decide whether the cache is valid.

    `args` may be `Dict`s, `NamedTuple`s, or plain values; they are
    converted to TOML-compatible nested dicts before hashing.
    """
    function params_hash(args...)
        d = Dict{String,Any}()
        for (k, v) in enumerate(args)
            d[string(k)] = _to_toml_compatible(v)
        end
        io = IOBuffer()
        TOML.print(io, d)
        return bytes2hex(sha256(take!(io)))[1:16]
    end

    function _to_toml_compatible(x)
        if x isa NamedTuple
            return Dict{String,Any}(string(k) => _to_toml_compatible(getfield(x, k))
                                    for k in keys(x))
        elseif x isa Dict
            return Dict{String,Any}(string(k) => _to_toml_compatible(v) for (k, v) in x)
        elseif x isa AbstractVector
            return [_to_toml_compatible(v) for v in x]
        elseif x isa Tuple
            return [_to_toml_compatible(v) for v in x]
        elseif x isa Symbol
            return string(x)
        elseif x === nothing
            return "<nothing>"
        else
            return x
        end
    end

    # ═══════════════════════════════════════════════════════════════════════
    # Meta (sidecar JSON-ish via TOML for zero deps)
    # ═══════════════════════════════════════════════════════════════════════

    """
        write_meta(path; kwargs...)

    Write a small TOML sidecar describing the run (timestamps, git sha,
    Julia version, schema version, plus any caller-supplied keys).
    """
    function write_meta(path::AbstractString; kwargs...)
        d = Dict{String,Any}(
            "timestamp"      => string(Dates.now()),
            "julia_version"  => string(VERSION),
            "schema_version" => "mist-v2",
        )
        for (k, v) in kwargs
            d[string(k)] = _to_toml_compatible(v)
        end
        mkpath(dirname(path))
        open(path, "w") do io
            TOML.print(io, d)
        end
        return path
    end

    """
        read_meta(path) -> Dict
    """
    read_meta(path::AbstractString) = TOML.parsefile(path)

    # ═══════════════════════════════════════════════════════════════════════
    # Overwrite preflight (batched "ask" prompt at sweep start)
    # ═══════════════════════════════════════════════════════════════════════

    """
        OverwriteDecision

    Result of `overwrite_preflight!`. Contains, for each candidate path,
    whether the orchestrator should `:write` (file absent or hash mismatch
    with user OK) or `:skip` (file present and hash matches, or user
    refused overwrite).
    """
    struct OverwriteDecision
        decisions::Dict{String,Symbol}
    end

    Base.getindex(d::OverwriteDecision, p::AbstractString) =
        get(d.decisions, p, :write)

    """
        overwrite_preflight!(candidates, policy; io = stdin, out = stdout)
            -> OverwriteDecision

    Decide, *before* the sweep starts, whether each existing artifact
    should be overwritten.

    `candidates` is a `Vector` of `(path, expected_hash)` tuples — one
    entry per artifact the sweep would write. `expected_hash` is the value
    `params_hash(...)` returns for the current config (or `nothing` if
    hash-based validation is not used for this artifact, in which case any
    existing file counts as a conflict).

    `policy` is one of `"ask"`, `"skip"`, or `"force"`:

    - `"force"` : every path is `:write`.
    - `"skip"`  : existing files with matching hash are `:skip`; existing
                  files with mismatching hash are also `:skip` (kept as-is)
                  with a warning logged. Missing files are `:write`.
    - `"ask"`   : existing files with matching hash are `:skip` silently.
                  Existing files with mismatching hash (or no hash to
                  check against) are listed in a single prompt; user
                  answers `y/N` once for the whole batch.
    """
    function overwrite_preflight!(candidates::AbstractVector, policy::AbstractString;
                                  io = stdin, out = stdout)
        decisions = Dict{String,Symbol}()
        conflicts = Tuple{String,Union{String,Nothing}}[]  # (path, expected_hash)

        for (path, expected_hash) in candidates
            if !isfile(path)
                decisions[path] = :write
                continue
            end
            existing = _read_hash_attr(path)
            if expected_hash !== nothing && existing !== nothing && existing == expected_hash
                decisions[path] = :skip                  # cache hit
                continue
            end
            push!(conflicts, (path, expected_hash))
        end

        if isempty(conflicts) || policy == "force"
            for (p, _) in conflicts
                decisions[p] = (policy == "force") ? :write : :skip
            end
            return OverwriteDecision(decisions)
        end

        if policy == "skip"
            for (p, _) in conflicts
                @warn "MISTStorage: keeping existing artifact (hash mismatch or unverifiable) under skip policy" path=p
                decisions[p] = :skip
            end
            return OverwriteDecision(decisions)
        end

        # policy == "ask": one batched prompt.
        println(out, "── MISTStorage: $(length(conflicts)) existing artifact(s) conflict with the current run ──")
        for (p, _) in conflicts
            println(out, "  $p")
        end
        print(out, "Overwrite ALL of the above? [y/N] ")
        flush(out)
        ans = strip(lowercase(readline(io)))
        approve = ans in ("y", "yes")
        for (p, _) in conflicts
            decisions[p] = approve ? :write : :skip
        end
        if approve
            println(out, "Will overwrite on write.")
        else
            println(out, "Keeping existing artifacts; conflicting points will be skipped.")
        end
        return OverwriteDecision(decisions)
    end

    # Best-effort: read a "params_hash" attribute from an HDF5 file. Returns
    # `nothing` when the file isn't a readable HDF5 or has no such attribute,
    # which the preflight then treats as a conflict (the safe default).
    function _read_hash_attr(path::AbstractString)
        try
            return h5open(path, "r") do f
                haskey(attributes(f), "params_hash") ?
                    String(read(attributes(f)["params_hash"])) : nothing
            end
        catch
            return nothing
        end
    end

    # ═══════════════════════════════════════════════════════════════════════
    # HDF5 payload I/O (PR-3a)
    # ═══════════════════════════════════════════════════════════════════════
    #
    # All writers create parent directories, set the `params_hash` root
    # attribute (used by `overwrite_preflight!` to detect cache hits), and
    # truncate any existing file. All readers return plain `NamedTuple`s.
    #
    # Schemas:
    #
    #  floquet.h5  (schema mist-floquet-v2: stores raw eigenbasis + both
    #               bare/adiabatic label sets so the projection method can
    #               be switched at read time without recomputing)
    #    /                       (attrs) params_hash, omega_d, method,
    #                                    schema_version
    #    /charge_amp_grid        (1-D Float64, shared across all n_g)
    #    /ng_<NNN>/              (attrs) n_g, ng_idx
    #      raw_eigenvals         (n_amp x n_states, Float64)
    #      raw_modes             (n_amp x n_states x n_states, ComplexF64)
    #                            -- raw_modes[i, j, :] is the j-th eigenvector
    #                               at amp i (column-major over states)
    #      mapping               (n_modes, Int) -- initial bare->eigvec mapping at amp=0
    #      labels_bare           (n_amp x n_modes, Int) -- bare-reference tracking
    #      labels_adiabatic      (n_amp x n_modes, Int) -- adiabatic tracking
    #      final_mapping_bare       (n_modes, Int)
    #      final_mapping_adiabatic  (n_modes, Int)
    #
    #  evolution.h5  (one per (n_g, transmission_amp) point)
    #    /                       (attrs) params_hash, n_g, transmission_amp,
    #                                    omega_d, ng_idx, amp_idx (or point_idx),
    #                                    schema_version
    #    /times                  (n_t Float64)             -- shared sesolve grid
    #    /n_bar_g                (n_t Float64, optional)   -- |alpha_g(t)|^2
    #    /n_bar_e                (n_t Float64, optional)
    #    /alpha_g_re, alpha_g_im (n_t Float64, optional)   -- raw alpha if available
    #    /alpha_e_re, alpha_e_im (n_t Float64, optional)
    #    /init_<I>/              I = 0,1,...
    #      states                (n_t x n_states, ComplexF64)
    #
    #  populations.h5  (one per (n_g, transmission_amp) point)
    #    /                       (attrs) params_hash, n_g, transmission_amp, schema_version
    #    /times                  (n_t Float64)
    #    /n_bar_g, /n_bar_e      (n_t Float64, optional)
    #    /init_<I>/
    #      floquet_pops          (n_t x n_modes Float64)
    #
    #  grid/populations/summary.h5
    #    /                       (attrs) params_hash, omega_d, schema_version
    #    /n_g_axis               (n_ng Float64)
    #    /transmission_amp_axis  (n_amp Float64)
    #    /times                  (n_t Float64)
    #    /init_<I>/
    #      pops                  (n_ng x n_amp x n_t x n_modes Float64)
    #      n_bar                 (n_ng x n_amp x n_t Float64, optional)

    const _SCHEMA_FLOQUET     = "mist-floquet-v2"
    const _SCHEMA_EVOLUTION   = "mist-evolution-v1"
    const _SCHEMA_POPULATIONS = "mist-populations-v1"
    const _SCHEMA_SUMMARY     = "mist-grid-summary-v1"

    # --------------- helpers ---------------

    function _set_attrs!(g, pairs)
        for (k, v) in pairs
            v === nothing && continue
            attributes(g)[String(k)] = v
        end
    end

    # Pack a Vector{Vector{Qobj}} (n_amp slots × n_modes per slot) into a 3-D
    # (n_amp x n_modes x n_states) ComplexF64 array. Accepts Qobj, raw vectors,
    # or anything with a `.data` field.
    function _pack_modes(tracked_modes::AbstractVector)
        n_amp   = length(tracked_modes)
        n_modes = length(tracked_modes[1])
        # Detect state dim from the first entry
        first_vec = _mode_vector(tracked_modes[1][1])
        n_states  = length(first_vec)
        out = Array{ComplexF64}(undef, n_amp, n_modes, n_states)
        for i in 1:n_amp, k in 1:n_modes
            v = _mode_vector(tracked_modes[i][k])
            length(v) == n_states ||
                error("write_floquet: mode dimension changed across grid (i=$i, k=$k)")
            @views out[i, k, :] .= v
        end
        return out
    end

    _mode_vector(x) = x isa AbstractVector ? collect(ComplexF64, x) :
                      hasproperty(x, :data) ? collect(ComplexF64, x.data) :
                      error("MISTStorage: cannot extract vector data from $(typeof(x))")

    function _stack_states(states::AbstractVector)
        n_t      = length(states)
        first_v  = _mode_vector(states[1])
        n_states = length(first_v)
        out = Array{ComplexF64}(undef, n_t, n_states)
        for i in 1:n_t
            v = _mode_vector(states[i])
            length(v) == n_states ||
                error("write_evolution: state dimension changed at i=$i")
            @views out[i, :] .= v
        end
        return out
    end

    # --------------- floquet.h5 ---------------

    """
        write_floquet(path; params_hash, omega_d, method,
                      charge_amp_grid, per_ng)

    Persist the Floquet-basis artifact (schema `mist-floquet-v2`). The file
    stores the raw eigenbasis at every amp plus both bare and adiabatic
    tracking-label sets, so the consumer can pick a projection reference at
    read time without recomputing the spectrum.

    `per_ng` is a `Vector` of `NamedTuple`s, one per swept n_g, each with
    fields:

        (n_g, ng_idx, raw_eigenvals, raw_modes, mapping,
         labels_bare, labels_adiabatic,
         final_mapping_bare, final_mapping_adiabatic)

    where `raw_eigenvals` is `(n_amp x n_states)` Float64,
    `raw_modes[i, j, :]` is the j-th eigenvector at amp i (ComplexF64),
    `mapping` is the bare->eigvec index map at amp=0, and
    `labels_bare` / `labels_adiabatic` are `(n_amp x n_modes)` Int matrices
    indexing into `raw_modes` along the j axis.
    """
    function write_floquet(path::AbstractString; params_hash::AbstractString,
                           omega_d::Real, method::AbstractString,
                           charge_amp_grid::AbstractVector,
                           per_ng::AbstractVector)
        mkpath(dirname(path))
        h5open(path, "w") do f
            _set_attrs!(f, (
                "params_hash"    => String(params_hash),
                "omega_d"        => Float64(omega_d),
                "method"         => String(method),
                "schema_version" => _SCHEMA_FLOQUET,
            ))
            f["charge_amp_grid"] = collect(Float64, charge_amp_grid)
            for entry in per_ng
                gname = "ng_" * lpad(entry.ng_idx, 3, '0')
                g = create_group(f, gname)
                _set_attrs!(g, (
                    "n_g"    => Float64(entry.n_g),
                    "ng_idx" => Int(entry.ng_idx),
                ))
                g["raw_eigenvals"]            = Array{Float64}(entry.raw_eigenvals)
                g["raw_modes"]                = Array{ComplexF64}(entry.raw_modes)
                g["mapping"]                  = collect(Int, entry.mapping)
                g["labels_bare"]              = Array{Int}(entry.labels_bare)
                g["labels_adiabatic"]         = Array{Int}(entry.labels_adiabatic)
                g["final_mapping_bare"]       = collect(Int, entry.final_mapping_bare)
                g["final_mapping_adiabatic"]  = collect(Int, entry.final_mapping_adiabatic)
            end
        end
        return path
    end

    """
        read_floquet(path) -> NamedTuple

    Returns `(params_hash, omega_d, method, charge_amp_grid, per_ng)`,
    where `per_ng` is a `Vector{NamedTuple}` mirroring the writer input.
    The caller picks `labels_bare` or `labels_adiabatic` at read time to
    reconstruct tracked modes from `raw_modes`.
    """
    function read_floquet(path::AbstractString)
        h5open(path, "r") do f
            attrs = attributes(f)
            params_hash = String(read(attrs["params_hash"]))
            omega_d     = Float64(read(attrs["omega_d"]))
            method      = String(read(attrs["method"]))
            charge_amp_grid = read(f["charge_amp_grid"])
            per_ng = NamedTuple[]
            for name in keys(f)
                startswith(name, "ng_") || continue
                g = f[name]
                push!(per_ng, (
                    n_g                     = Float64(read(attributes(g)["n_g"])),
                    ng_idx                  = Int(read(attributes(g)["ng_idx"])),
                    raw_eigenvals           = read(g["raw_eigenvals"]),
                    raw_modes               = read(g["raw_modes"]),
                    mapping                 = read(g["mapping"]),
                    labels_bare             = read(g["labels_bare"]),
                    labels_adiabatic        = read(g["labels_adiabatic"]),
                    final_mapping_bare      = read(g["final_mapping_bare"]),
                    final_mapping_adiabatic = read(g["final_mapping_adiabatic"]),
                ))
            end
            sort!(per_ng, by = x -> x.ng_idx)
            return (; params_hash, omega_d, method, charge_amp_grid, per_ng)
        end
    end

    # --------------- evolution.h5 ---------------

    """
        write_evolution(path; params_hash, point, omega_d, times, inits,
                        n_bar_g = nothing, n_bar_e = nothing,
                        alpha_g = nothing, alpha_e = nothing)

    Persist sesolve trajectories for one sweep point. `point` is a NamedTuple
    carrying `n_g`, `transmission_amp`, and either `(ng_idx, amp_idx)` (grid)
    or `point_idx` (list). `inits` is `Dict{Int, NamedTuple}` keyed by
    initial-state index (0-based), each value carrying `states::Vector`.
    `alpha_g`/`alpha_e` may be complex vectors `α(times)`.
    """
    function write_evolution(path::AbstractString; params_hash::AbstractString,
                             point, omega_d::Real,
                             times::AbstractVector,
                             inits::AbstractDict,
                             n_bar_g = nothing, n_bar_e = nothing,
                             alpha_g = nothing, alpha_e = nothing)
        mkpath(dirname(path))
        h5open(path, "w") do f
            attrs = (
                "params_hash"      => String(params_hash),
                "n_g"              => Float64(point.n_g),
                "transmission_amp" => Float64(point.transmission_amp),
                "omega_d"          => Float64(omega_d),
                "schema_version"   => _SCHEMA_EVOLUTION,
                "ng_idx"     => hasproperty(point, :ng_idx)    ? Int(point.ng_idx)    : nothing,
                "amp_idx"    => hasproperty(point, :amp_idx)   ? Int(point.amp_idx)   : nothing,
                "point_idx"  => hasproperty(point, :point_idx) ? Int(point.point_idx) : nothing,
            )
            _set_attrs!(f, attrs)
            f["times"] = collect(Float64, times)
            n_bar_g === nothing || (f["n_bar_g"] = collect(Float64, n_bar_g))
            n_bar_e === nothing || (f["n_bar_e"] = collect(Float64, n_bar_e))
            if alpha_g !== nothing
                f["alpha_g_re"] = real.(collect(ComplexF64, alpha_g))
                f["alpha_g_im"] = imag.(collect(ComplexF64, alpha_g))
            end
            if alpha_e !== nothing
                f["alpha_e_re"] = real.(collect(ComplexF64, alpha_e))
                f["alpha_e_im"] = imag.(collect(ComplexF64, alpha_e))
            end
            for (i, payload) in inits
                gname = "init_" * lpad(Int(i), 2, '0')
                g = create_group(f, gname)
                g["states"] = _stack_states(payload.states)
            end
        end
        return path
    end

    """
        read_evolution(path) -> NamedTuple
    """
    function read_evolution(path::AbstractString)
        h5open(path, "r") do f
            a = attributes(f)
            base = (
                params_hash      = String(read(a["params_hash"])),
                n_g              = Float64(read(a["n_g"])),
                transmission_amp = Float64(read(a["transmission_amp"])),
                omega_d          = Float64(read(a["omega_d"])),
                times            = read(f["times"]),
            )
            n_bar_g = haskey(f, "n_bar_g") ? read(f["n_bar_g"]) : nothing
            n_bar_e = haskey(f, "n_bar_e") ? read(f["n_bar_e"]) : nothing
            alpha_g = haskey(f, "alpha_g_re") ?
                complex.(read(f["alpha_g_re"]), read(f["alpha_g_im"])) : nothing
            alpha_e = haskey(f, "alpha_e_re") ?
                complex.(read(f["alpha_e_re"]), read(f["alpha_e_im"])) : nothing
            inits = Dict{Int, NamedTuple}()
            for name in keys(f)
                startswith(name, "init_") || continue
                idx = parse(Int, name[6:end])
                g = f[name]
                inits[idx] = (states = read(g["states"]),)
            end
            return (; base..., n_bar_g, n_bar_e, alpha_g, alpha_e, inits)
        end
    end

    # --------------- populations.h5 ---------------

    """
        write_populations(path; params_hash, point, times, inits,
                          n_bar_g = nothing, n_bar_e = nothing)

    `inits` is `Dict{Int, NamedTuple}`; each value must carry
    `floquet_pops::AbstractMatrix` of size `(n_t, n_modes)`.
    """
    function write_populations(path::AbstractString; params_hash::AbstractString,
                               point,
                               times::AbstractVector,
                               inits::AbstractDict,
                               n_bar_g = nothing, n_bar_e = nothing)
        mkpath(dirname(path))
        h5open(path, "w") do f
            _set_attrs!(f, (
                "params_hash"      => String(params_hash),
                "n_g"              => Float64(point.n_g),
                "transmission_amp" => Float64(point.transmission_amp),
                "schema_version"   => _SCHEMA_POPULATIONS,
            ))
            f["times"] = collect(Float64, times)
            n_bar_g === nothing || (f["n_bar_g"] = collect(Float64, n_bar_g))
            n_bar_e === nothing || (f["n_bar_e"] = collect(Float64, n_bar_e))
            for (i, payload) in inits
                gname = "init_" * lpad(Int(i), 2, '0')
                g = create_group(f, gname)
                g["floquet_pops"] = Array{Float64}(payload.floquet_pops)
            end
        end
        return path
    end

    """
        read_populations(path) -> NamedTuple
    """
    function read_populations(path::AbstractString)
        h5open(path, "r") do f
            a = attributes(f)
            inits = Dict{Int, NamedTuple}()
            for name in keys(f)
                startswith(name, "init_") || continue
                idx = parse(Int, name[6:end])
                g = f[name]
                inits[idx] = (floquet_pops = read(g["floquet_pops"]),)
            end
            return (
                params_hash      = String(read(a["params_hash"])),
                n_g              = Float64(read(a["n_g"])),
                transmission_amp = Float64(read(a["transmission_amp"])),
                times            = read(f["times"]),
                n_bar_g          = haskey(f, "n_bar_g") ? read(f["n_bar_g"]) : nothing,
                n_bar_e          = haskey(f, "n_bar_e") ? read(f["n_bar_e"]) : nothing,
                inits            = inits,
            )
        end
    end

    # --------------- grid summary.h5 ---------------

    """
        write_grid_summary(path; params_hash, omega_d,
                           n_g_axis, transmission_amp_axis, times,
                           pops_by_init, n_bar_by_init = nothing)

    `pops_by_init` is `Dict{Int, Array{Float64,4}}` of shape
    `(n_ng, n_amp, n_t, n_modes)`. Optional `n_bar_by_init` is
    `Dict{Int, Array{Float64,3}}` of shape `(n_ng, n_amp, n_t)`.
    """
    function write_grid_summary(path::AbstractString; params_hash::AbstractString,
                                omega_d::Real,
                                n_g_axis::AbstractVector,
                                transmission_amp_axis::AbstractVector,
                                times::AbstractVector,
                                pops_by_init::AbstractDict,
                                n_bar_by_init = nothing)
        mkpath(dirname(path))
        h5open(path, "w") do f
            _set_attrs!(f, (
                "params_hash"    => String(params_hash),
                "omega_d"        => Float64(omega_d),
                "schema_version" => _SCHEMA_SUMMARY,
            ))
            f["n_g_axis"]              = collect(Float64, n_g_axis)
            f["transmission_amp_axis"] = collect(Float64, transmission_amp_axis)
            f["times"]                 = collect(Float64, times)
            for (i, pops) in pops_by_init
                gname = "init_" * lpad(Int(i), 2, '0')
                g = create_group(f, gname)
                g["pops"] = Array{Float64}(pops)
                if n_bar_by_init !== nothing && haskey(n_bar_by_init, i)
                    g["n_bar"] = Array{Float64}(n_bar_by_init[i])
                end
            end
        end
        return path
    end

    """
        read_grid_summary(path) -> NamedTuple
    """
    function read_grid_summary(path::AbstractString)
        h5open(path, "r") do f
            a = attributes(f)
            inits = Dict{Int, NamedTuple}()
            for name in keys(f)
                startswith(name, "init_") || continue
                idx = parse(Int, name[6:end])
                g = f[name]
                inits[idx] = (
                    pops  = read(g["pops"]),
                    n_bar = haskey(g, "n_bar") ? read(g["n_bar"]) : nothing,
                )
            end
            return (
                params_hash           = String(read(a["params_hash"])),
                omega_d               = Float64(read(a["omega_d"])),
                n_g_axis              = read(f["n_g_axis"]),
                transmission_amp_axis = read(f["transmission_amp_axis"]),
                times                 = read(f["times"]),
                inits                 = inits,
            )
        end
    end

end # module MISTStorage
