module MISTStorage

    using Printf, SHA, TOML, Dates
    using HDF5

    export format_param, point_label, sweep_level_key
    export device_root, task_root, task_paths, point_paths, grid_point_h5
    export params_hash, write_meta, read_meta
    export overwrite_preflight!, OverwriteDecision
    # PR-3a: HDF5 payload I/O
    export write_floquet, read_floquet
    export write_evolution, read_evolution
    export write_populations, read_populations
    export write_grid_summary, read_grid_summary
    export references_in, inspect_artifact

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
        sweep_level_key(point) -> Symbol

    Name of the second sweep axis (next to `n_g`) carried by `point`, a
    NamedTuple from `expand_sweep`: `:n_photon` when the photon number n(t)
    is given directly (`[photon]`), else `:transmission_amp`.
    """
    sweep_level_key(point) = hasproperty(point, :n_photon) ? :n_photon : :transmission_amp

    """
        point_label(; n_g, transmission_amp = nothing, n_photon = nothing,
                    digits = 4) -> String

    Filename-safe label for a single sweep point. Exactly one of
    `transmission_amp` / `n_photon` (the second sweep axis) must be given.

        n_g = 0.25, transmission_amp = 0.03  ->  "ng_2p5000em01_amp_3p0000em02"
        n_g = 0.25, n_photon = 40            ->  "ng_2p5000em01_n_4p0000ep01"
    """
    function point_label(; n_g::Real, transmission_amp = nothing, n_photon = nothing,
                         digits::Int = 4)
        (transmission_amp === nothing) == (n_photon === nothing) &&
            error("point_label: give exactly one of transmission_amp / n_photon")
        level = transmission_amp === nothing ?
            "n_$(format_param(n_photon; digits))" :
            "amp_$(format_param(transmission_amp; digits))"
        return "ng_$(format_param(n_g; digits))_$level"
    end

    function _point_label(point)
        lk = sweep_level_key(point)
        return point_label(; n_g = point.n_g, lk => getproperty(point, lk))
    end

    # (level attribute name => value) for the HDF5 root attrs of a point file.
    function _level_attr(point)
        lk = sweep_level_key(point)
        return String(lk) => Float64(getproperty(point, lk))
    end

    # Which level attribute a point file carries (see `_level_attr`).
    _read_level_key(attrs) = haskey(attrs, "n_photon") ? :n_photon : :transmission_amp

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
    #        grid/                          (only when sweep.mode = "grid")
    #          floquet.h5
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
      grid_root, grid_evolution_dir,
        floquet_h5                    - single floquet-basis artifact (grid mode)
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
            grid_root             = joinpath(troot, "grid"),
            floquet_h5            = joinpath(troot, "grid", "floquet.h5"),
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
    `ng_idx`, `amp_idx`, `n_g`, and `transmission_amp` or `n_photon`).
    """
    function grid_point_h5(paths, point)
        i = lpad(point.ng_idx, 3, '0')
        j = lpad(point.amp_idx, 3, '0')
        lbl = _point_label(point)
        return joinpath(paths.grid_evolution_dir, "i$(i)_j$(j)_$(lbl).h5")
    end

    """
        point_paths(paths, point) -> NamedTuple

    Per-point directory layout for list mode. `point` must carry
    `point_idx`, `n_g`, and `transmission_amp` or `n_photon`.
    """
    function point_paths(paths, point)
        idx = lpad(point.point_idx, 3, '0')
        lbl = _point_label(point)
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
                refs = _read_reference_labels(p)
                if isempty(refs)
                    @warn "MISTStorage: keeping existing artifact (hash mismatch or unverifiable) under skip policy" path=p
                else
                    @warn "MISTStorage: keeping existing artifact (hash mismatch or unverifiable) under skip policy" path=p references=refs
                end
                decisions[p] = :skip
            end
            return OverwriteDecision(decisions)
        end

        # policy == "ask": one batched prompt.
        println(out, "── MISTStorage: $(length(conflicts)) existing artifact(s) conflict with the current run ──")
        for (p, _) in conflicts
            refs = _read_reference_labels(p)
            suffix = isempty(refs) ? "" : "   [refs: " * join(refs, ", ") * "]"
            println(out, "  $p$suffix")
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

    # Best-effort: enumerate the projection-reference labels (e.g. "bare",
    # "adiabatic") stored inside an existing HDF5 artifact. Used by
    # `overwrite_preflight!` to surface, in the conflict prompt / warning,
    # *which* references the on-disk file currently carries so the user can
    # decide whether overwriting is actually destructive.
    #
    # Recognised v3 layouts:
    #   - floquet.h5     : `/ng_<NNN>/labels/<ref>/...`
    #   - populations.h5 : `/init_<NN>/<ref>/floquet_pops`
    #   - summary.h5     : `/init_<NN>/<ref>/pops`
    # Returns an empty `Vector{String}` for unreadable / unrelated files.
    function _read_reference_labels(path::AbstractString)
        refs = String[]
        try
            h5open(path, "r") do f
                seen = Set{String}()
                for name in keys(f)
                    if startswith(name, "ng_")
                        g = f[name]
                        if haskey(g, "labels")
                            for r in keys(g["labels"])
                                push!(seen, String(r))
                            end
                        end
                    elseif startswith(name, "init_")
                        g = f[name]
                        for child in keys(g)
                            child == "n_bar" && continue
                            push!(seen, String(child))
                        end
                    end
                end
                append!(refs, sort!(collect(seen)))
            end
        catch
            # leave refs empty
        end
        return refs
    end

    """
        references_in(path) -> Vector{String}

    List the projection-reference labels (e.g. `"bare"`, `"adiabatic"`)
    stored inside a MIST HDF5 artifact. Recognises all v3 layouts —
    `floquet.h5`, `populations.h5`, and grid `summary.h5`. Returns an
    empty vector for unrelated or unreadable files (including
    `evolution.h5`, which is reference-agnostic).
    """
    references_in(path::AbstractString) = _read_reference_labels(path)

    """
        inspect_artifact(path; io = stdout) -> NamedTuple

    Pretty-print a one-line summary of a MIST HDF5 artifact and return the
    salient metadata as a NamedTuple. Useful from the REPL / notebook to
    confirm what an on-disk file actually contains without launching an
    external viewer.

    Reported fields (when present): `params_hash`, `schema_version`,
    `references`, and the file size.
    """
    function inspect_artifact(path::AbstractString; io::IO = stdout)
        if !isfile(path)
            println(io, "[missing] $path")
            return (; path, exists = false)
        end
        hash    = _read_hash_attr(path)
        refs    = _read_reference_labels(path)
        schema  = _read_schema_attr(path)
        size_kb = round(filesize(path) / 1024; digits = 1)
        ref_str = isempty(refs) ? "(none)" : join(refs, ", ")
        println(io, "[ok] $path")
        println(io, "     schema      = ", schema === nothing ? "?" : schema)
        println(io, "     params_hash = ", hash   === nothing ? "?" : hash)
        println(io, "     references  = ", ref_str)
        println(io, "     size        = $(size_kb) KiB")
        return (; path, exists = true, params_hash = hash,
                  schema_version = schema, references = refs,
                  size_bytes = filesize(path))
    end

    function _read_schema_attr(path::AbstractString)
        try
            return h5open(path, "r") do f
                haskey(attributes(f), "schema_version") ?
                    String(read(attributes(f)["schema_version"])) : nothing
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
    #  (Detailed v3 schema documented below near the writer functions.)
    #
    #  The second sweep axis ("level") is `transmission_amp` (n(t) solved from
    #  the drive) or `n_photon` (n(t) given by [photon]); point files carry
    #  whichever one the sweep used, and the grid summary names its axis
    #  `<level>_axis`.
    #
    #  evolution.h5  (one per (n_g, level) point)
    #    /                       (attrs) params_hash, n_g, transmission_amp
    #                                    | n_photon, omega_d,
    #                                    ng_idx, amp_idx (or point_idx),
    #                                    schema_version
    #    /times                  (n_t Float64)             -- shared sesolve grid
    #    /n_bar_g                (n_t Float64, optional)   -- |alpha_g(t)|^2
    #    /n_bar_e                (n_t Float64, optional)
    #    /alpha_g_re, alpha_g_im (n_t Float64, optional)   -- raw alpha if available
    #    /alpha_e_re, alpha_e_im (n_t Float64, optional)
    #    /init_<I>/              I = 0,1,...
    #      states                (n_t x n_states, ComplexF64)
    #
    #  floquet.h5 / populations.h5 / grid summary.h5 schemas: see writer
    #  docstrings below (schemas mist-floquet-v3, mist-populations-v2,
    #  mist-grid-summary-v2).

    #  floquet.h5  (schema mist-floquet-v3: per-reference subgroups so new
    #               projection methods can be added without a schema bump)
    #    /                       (attrs) params_hash, omega_d, method,
    #                                    schema_version
    #    /charge_amp_grid        (1-D Float64, shared across all n_g)
    #    /ng_<NNN>/              (attrs) n_g, ng_idx
    #      raw_eigenvals         (n_amp x n_states, Float64)
    #      raw_modes             (n_amp x n_states x n_states, ComplexF64)
    #                            -- raw_modes[i, j, :] is the j-th eigenvector
    #                               at amp i (column-major over states)
    #      mapping               (n_modes, Int) -- initial bare->eigvec at amp=0
    #      labels/<ref>/         one subgroup per registered reference
    #                            (e.g. "bare", "adiabatic")
    #        labels              (n_amp x n_modes, Int)
    #        final_mapping       (n_modes, Int)
    #
    #  evolution.h5 / grid/evolution/*.h5
    #    (unchanged — raw states are projection-method-agnostic)
    #
    #  populations.h5  (schema mist-populations-v2)
    #    /                       (attrs) params_hash, n_g, transmission_amp
    #                                    | n_photon, schema_version
    #    /times, /n_bar_g, /n_bar_e
    #    /init_<II>/<ref>/floquet_pops  (n_t x n_modes Float64)
    #
    #  grid/populations/summary.h5  (schema mist-grid-summary-v2)
    #    /                       (attrs) params_hash, omega_d, schema_version
    #    /n_g_axis, /transmission_amp_axis | /n_photon_axis, /times
    #    /init_<II>/n_bar        (n_ng x n_amp x n_t Float64, optional)
    #    /init_<II>/<ref>/pops   (n_ng x n_amp x n_t x n_modes Float64)

    const _SCHEMA_FLOQUET     = "mist-floquet-v3"
    const _SCHEMA_EVOLUTION   = "mist-evolution-v1"
    const _SCHEMA_POPULATIONS = "mist-populations-v2"
    const _SCHEMA_SUMMARY     = "mist-grid-summary-v2"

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

    Persist the Floquet-basis artifact (schema `mist-floquet-v3`). The file
    stores the raw eigenbasis at every amp and a per-reference subgroup of
    tracking labels, so the consumer picks a projection reference at read
    time without recomputing the spectrum, and new reference methods can be
    added without bumping the schema.

    `per_ng` is a `Vector` of `NamedTuple`s, one per swept n_g, each with
    fields:

        (n_g, ng_idx, raw_eigenvals, raw_modes, mapping,
         labels :: Dict{String, AbstractMatrix{<:Integer}},
         final_mapping :: Dict{String, AbstractVector{<:Integer}})

    where `raw_eigenvals` is `(n_amp x n_states)` Float64,
    `raw_modes[i, j, :]` is the j-th eigenvector at amp i (ComplexF64),
    `mapping` is the bare->eigvec index map at amp=0, and the keys of
    `labels` / `final_mapping` are the registered reference names
    (e.g. "bare", "adiabatic"). Each `labels[ref]` is `(n_amp x n_modes)`,
    each `final_mapping[ref]` is `(n_modes,)`.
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
                g["raw_eigenvals"] = Array{Float64}(entry.raw_eigenvals)
                g["raw_modes"]     = Array{ComplexF64}(entry.raw_modes)
                g["mapping"]       = collect(Int, entry.mapping)
                lg = create_group(g, "labels")
                for (ref, lbl) in entry.labels
                    haskey(entry.final_mapping, ref) ||
                        error("write_floquet: missing final_mapping for reference \"$ref\"")
                    rg = create_group(lg, String(ref))
                    rg["labels"]        = Array{Int}(lbl)
                    rg["final_mapping"] = collect(Int, entry.final_mapping[ref])
                end
            end
        end
        return path
    end

    """
        read_floquet(path) -> NamedTuple

    Returns `(params_hash, omega_d, method, charge_amp_grid, per_ng)`,
    where each `per_ng` entry mirrors the writer input with `labels` /
    `final_mapping` returned as `Dict{String, ...}` keyed by reference
    name. Use `keys(per_ng[i].labels)` to discover available references.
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
                labels        = Dict{String, Matrix{Int}}()
                final_mapping = Dict{String, Vector{Int}}()
                if haskey(g, "labels")
                    lg = g["labels"]
                    for ref in keys(lg)
                        rg = lg[ref]
                        labels[String(ref)]        = read(rg["labels"])
                        final_mapping[String(ref)] = read(rg["final_mapping"])
                    end
                end
                push!(per_ng, (
                    n_g           = Float64(read(attributes(g)["n_g"])),
                    ng_idx        = Int(read(attributes(g)["ng_idx"])),
                    raw_eigenvals = read(g["raw_eigenvals"]),
                    raw_modes     = read(g["raw_modes"]),
                    mapping       = read(g["mapping"]),
                    labels        = labels,
                    final_mapping = final_mapping,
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
    carrying `n_g`, `transmission_amp` or `n_photon`, and either
    `(ng_idx, amp_idx)` (grid) or `point_idx` (list). `inits` is `Dict{Int, NamedTuple}` keyed by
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
                _level_attr(point),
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
            lk = _read_level_key(a)
            base = NamedTuple{(:params_hash, :n_g, lk, :omega_d, :times)}((
                String(read(a["params_hash"])),
                Float64(read(a["n_g"])),
                Float64(read(a[String(lk)])),
                Float64(read(a["omega_d"])),
                read(f["times"]),
            ))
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

    Per-point populations file (schema `mist-populations-v2`). Each entry of
    `inits` is a `Dict{Int, NamedTuple}` whose payload carries
    `floquet_pops::Dict{String, AbstractMatrix}` keyed by reference name,
    each matrix of size `(n_t, n_modes)`.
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
                _level_attr(point),
                "schema_version"   => _SCHEMA_POPULATIONS,
            ))
            f["times"] = collect(Float64, times)
            n_bar_g === nothing || (f["n_bar_g"] = collect(Float64, n_bar_g))
            n_bar_e === nothing || (f["n_bar_e"] = collect(Float64, n_bar_e))
            for (i, payload) in inits
                gname = "init_" * lpad(Int(i), 2, '0')
                g = create_group(f, gname)
                for (ref, pops) in payload.floquet_pops
                    rg = create_group(g, String(ref))
                    rg["floquet_pops"] = Array{Float64}(pops)
                end
            end
        end
        return path
    end

    """
        read_populations(path) -> NamedTuple

    `inits[i].floquet_pops` is a `Dict{String, Matrix{Float64}}` keyed by
    reference name.
    """
    function read_populations(path::AbstractString)
        h5open(path, "r") do f
            a = attributes(f)
            inits = Dict{Int, NamedTuple}()
            for name in keys(f)
                startswith(name, "init_") || continue
                idx = parse(Int, name[6:end])
                g = f[name]
                pops = Dict{String, Matrix{Float64}}()
                for ref in keys(g)
                    rg = g[ref]
                    pops[String(ref)] = read(rg["floquet_pops"])
                end
                inits[idx] = (floquet_pops = pops,)
            end
            lk = _read_level_key(a)
            return NamedTuple{(:params_hash, :n_g, lk, :times,
                               :n_bar_g, :n_bar_e, :inits)}((
                String(read(a["params_hash"])),
                Float64(read(a["n_g"])),
                Float64(read(a[String(lk)])),
                read(f["times"]),
                haskey(f, "n_bar_g") ? read(f["n_bar_g"]) : nothing,
                haskey(f, "n_bar_e") ? read(f["n_bar_e"]) : nothing,
                inits,
            ))
        end
    end

    # --------------- grid summary.h5 ---------------

    """
        write_grid_summary(path; params_hash, omega_d,
                           n_g_axis, level_key, level_axis, times,
                           pops_by_init, n_bar_by_init = nothing)

    Schema `mist-grid-summary-v2`. `level_key` is the second sweep axis
    (`:transmission_amp` or `:n_photon`); `level_axis` is stored as
    `<level_key>_axis`. `pops_by_init` is
    `Dict{Int, Dict{String, Array{Float64,4}}}` (init_idx -> reference name
    -> 4-D `(n_ng, n_level, n_t, n_modes)` array). Optional `n_bar_by_init`
    is `Dict{Int, Array{Float64,3}}` of shape `(n_ng, n_level, n_t)` and is
    reference-independent.
    """
    function write_grid_summary(path::AbstractString; params_hash::AbstractString,
                                omega_d::Real,
                                n_g_axis::AbstractVector,
                                level_key::Symbol,
                                level_axis::AbstractVector,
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
            f["n_g_axis"]               = collect(Float64, n_g_axis)
            f["$(level_key)_axis"]      = collect(Float64, level_axis)
            f["times"]                  = collect(Float64, times)
            for (i, pops_by_ref) in pops_by_init
                gname = "init_" * lpad(Int(i), 2, '0')
                g = create_group(f, gname)
                if n_bar_by_init !== nothing && haskey(n_bar_by_init, i)
                    g["n_bar"] = Array{Float64}(n_bar_by_init[i])
                end
                for (ref, pops) in pops_by_ref
                    rg = create_group(g, String(ref))
                    rg["pops"] = Array{Float64}(pops)
                end
            end
        end
        return path
    end

    """
        read_grid_summary(path) -> NamedTuple

    `inits[i].pops` is a `Dict{String, Array{Float64,4}}` keyed by reference
    name. The level axis comes back under its stored name
    (`transmission_amp_axis` or `n_photon_axis`); `level_key` says which.
    """
    function read_grid_summary(path::AbstractString)
        h5open(path, "r") do f
            a = attributes(f)
            inits = Dict{Int, NamedTuple}()
            for name in keys(f)
                startswith(name, "init_") || continue
                idx = parse(Int, name[6:end])
                g = f[name]
                pops = Dict{String, Array{Float64,4}}()
                for child in keys(g)
                    child == "n_bar" && continue
                    rg = g[child]
                    pops[String(child)] = read(rg["pops"])
                end
                inits[idx] = (
                    pops  = pops,
                    n_bar = haskey(g, "n_bar") ? read(g["n_bar"]) : nothing,
                )
            end
            lk = haskey(f, "n_photon_axis") ? :n_photon : :transmission_amp
            return NamedTuple{(:params_hash, :omega_d, :n_g_axis, :level_key,
                               Symbol(lk, "_axis"), :times, :inits)}((
                String(read(a["params_hash"])),
                Float64(read(a["omega_d"])),
                read(f["n_g_axis"]),
                lk,
                read(f["$(lk)_axis"]),
                read(f["times"]),
                inits,
            ))
        end
    end

end # module MISTStorage
