# From measurements of a flux line to the `tails` of [lines]: a step response as exponentials, and what is left of
# it behind a filter. Included by workflow.jl; `lines_from_run.jl` is the command.

using HDF5, JSON

"""
    step_tails(t, y; n = 3) -> (; tails, sigma, scale, rms)

`y(t) = scale * (1 + sum(A exp(-t / tau)))` with `n` time constants (ns). For given time constants the rest is linear,
so they are searched on a grid and then refined, which needs no starting values. `scale` takes back what the
experiment called 1 (its last points). `sigma`: of each A, at the time constants found.

Two exponentials describe a line that creeps from 2 to 200 ns well to the eye and miss what it leaves behind a gate;
hence three.
"""
function step_tails(t, y; n::Int = 3)
    length(t) == length(y) || throw(ArgumentError("step_tails: $(length(t)) times and $(length(y)) values"))
    length(t) > 2n + 1 || throw(ArgumentError("step_tails: $(length(t)) points do not determine $n exponentials"))
    lo, hi = max(minimum(t), (maximum(t) - minimum(t)) / 1000) / 2, 2 * maximum(t)
    X(u) = [k == 0 ? 1.0 : exp(-x / u[k]) for x in t, k in 0:n]
    miss(u) = (A = X(u); sum(abs2, A * (A \ y) .- y))
    grid = exp.(range(log(lo), log(hi); length = n >= 3 ? 16 : 40))
    best, at_ = Inf, grid[1:n]
    for c in _choose(length(grid), n)
        x = miss(grid[c])
        x < best && ((best, at_) = (x, grid[c]))
    end
    step = log(grid[2] / grid[1])
    while step > 1e-4
        moved = false
        for k in 1:n, s in (step, -step)
            u = copy(at_)
            u[k] *= exp(s)
            lo <= u[k] <= hi || continue
            x = miss(u)
            x < best && ((best, at_, moved) = (x, u, true))
        end
        moved || (step /= 2)
    end
    A = X(at_)
    c = A \ y
    s2 = best / (length(y) - 2n - 1)
    cov = s2 .* inv(A' * A)
    order = sortperm(at_)
    return (tails = [(c[k+1] / c[1], at_[k]) for k in order], sigma = [sqrt(cov[k+1, k+1]) / abs(c[1]) for k in order],
            scale = c[1], rms = sqrt(best / length(y)))
end

_choose(m, n) = n == 1 ? [[i] for i in 1:m] : [[c; i] for c in _choose(m, n - 1) for i in last(c)+1:m]

"""The step response of tails at `t` (ns)."""
response(tails, t) = 1 + sum(A * exp(-t / u) for (A, u) in tails; init = 0.0)

"""
    behind(tails, filter; together = false) -> tails

What is left of a line behind a filter that undoes `filter = [(A, tau), ...]`. Its stages follow one another, each the
inverse of `1 + A exp(-t/tau)` (a Qblox output); with `together = true` it is the inverse of their sum (the
`exponential_filter` of an LF-FEM). As rational functions of s, so nothing is approximated.
"""
function behind(tails, filter; together = false)
    N, D = _transfer(tails)
    for f in (together ? [filter] : [[x] for x in filter])
        isempty(f) && continue
        n, d = _transfer(f)
        N, D = _times(N, d), _times(D, n)
    end
    length(D) == 1 && return Tuple{Float64,Float64}[]
    out = Tuple{Float64,Float64}[]
    slope = [k * D[k+1] for k in 1:length(D)-1]
    for p in _roots(D)
        abs(imag(p)) < 1e-6 * abs(p) && real(p) < 0 || throw(ArgumentError("behind: this filter on this line rings or grows"))
        A = real(evalpoly(p, N) / (p * evalpoly(p, slope)))          # the residue of H(s) / s
        abs(A) > 1e-9 && push!(out, (A, -1 / real(p)))
    end
    return sort!(out; by = last)
end

"""`1 + sum(A s tau / (1 + s tau))` as two polynomials in s, lowest power first."""
function _transfer(tails)
    D = foldl(_times, ([1.0, u] for (_, u) in tails); init = [1.0])
    N = copy(D)
    for (i, (A, u)) in enumerate(tails)
        p = foldl(_times, ([1.0, v] for (j, (_, v)) in enumerate(tails) if j != i); init = [0.0, A * u])
        N[1:length(p)] .+= p
    end
    return N, D
end
function _times(a, b)
    c = zeros(length(a) + length(b) - 1)
    for i in eachindex(a), j in eachindex(b)
        c[i+j-1] += a[i] * b[j]
    end
    return c
end
"""Roots of a polynomial, lowest power first, by its companion matrix in units of its middle root."""
function _roots(c)
    n = length(c) - 1
    u = abs(c[1] / c[end])^(1 / n)
    d = [c[k+1] * u^k for k in 0:n]
    C = zeros(n, n)
    for k in 1:n
        k > 1 && (C[k, k-1] = 1)
        C[k, n] = -d[k] / d[end]
    end
    return u .* eigvals(C)
end

"""
    read_step(run; target) -> (t, y, target)

The step response a cryoscope run of SCQO stored (`qubit_ramsey_cryoscope`, `qubit_spectroscopy_cryoscope`), ns.
A point of the Ramsey one is the flux between its duration and the one before.
"""
function read_step(run; target = nothing)
    target = _target(run, target)
    dir = joinpath(run, "analysis", target)
    for (file, axis_) in (("ramsey_cryoscope_plotdata.nc", "duration"), ("spectroscopy_cryoscope_plotdata.nc", "wait_time"))
        path = joinpath(dir, file)
        isfile(path) || continue
        t, y = h5open(f -> (1e9 .* read(f[axis_]), Float64.(read(f["step_response"]))), path, "r")
        axis_ == "duration" && (t = t .- (t[2] - t[1]) / 2)
        ok = isfinite.(y)
        return t[ok], y[ok], target
    end
    throw(ArgumentError("$run: no cryoscope result for $target"))
end

"""
    read_tail(run; target) -> tails

The slow end of a line from `qubit_ramsey_flux_tail`, which reads what a long pulse leaves: a pulse that lasted
`T` leaves `-A (1 - exp(-T/tau))` of itself.
"""
function read_tail(run; target = nothing)
    target = _target(run, target)
    fit = JSON.parsefile(joinpath(run, "result.json"))["fit"][target]
    haskey(fit, "tail_amp_1") || throw(ArgumentError("$run: not a qubit_ramsey_flux_tail run"))
    T = Float64(JSON.parsefile(joinpath(run, "parameters.json"))["pulse_len_ns"])
    return [(-Float64(a) / (1 - exp(-T / u)), Float64(u)) for (a, u) in ((fit["tail_amp_$i"], fit["tail_tau_$(i)_ns"]) for i in 1:2)
            if a !== nothing && u !== nothing]
end

function _target(run, target)
    isdir(joinpath(run, "analysis")) || throw(ArgumentError("$run is not a run folder with an analysis"))
    all_ = filter(x -> isdir(joinpath(run, "analysis", x)), readdir(joinpath(run, "analysis")))
    target === nothing && length(all_) == 1 && return only(all_)
    target !== nothing && string(target) in all_ && return string(target)
    throw(ArgumentError("$run: say which target; it has $(join(all_, ", "))"))
end
