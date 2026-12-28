# Floquet spectrum of a driven transmon against the charge drive amplitude, and how strongly |0>
# and |1> hybridize: Theta = 1 - |<c|psi>|^2 (arXiv:2501.09161, Eq. S30), about 0 away from a
# resonance and 1/2 on one. No time evolution.
#
# reference "bare": |c> is the undriven state, so the smooth ac Stark background is in Theta too.
# reference "adiabatic": |c> is the mode at the previous amplitude, so a resonance is a narrow spike
# whose height depends on amp_step.

module FloquetHybridization

using SCQ, LinearAlgebra

function read_case(dir)
    c = open_case(dir; sections = ("drive", "sweep"))
    dr = section(c, "drive"; required = ("element", "freq", "amp_step", "amp_max"), optional = ("reference",))
    sw = section(c, "sweep"; optional = ("ng", "ej_ec_ratio"))
    e, f_d = task_element(c, dr["element"], "[drive] element"), Float64(dr["freq"])
    refs = String.(vcat(get(dr, "reference", "adiabatic")))
    all(in(SCQ.Floquet.REFERENCES), refs) || throw(ArgumentError("[drive] reference: unknown name in $refs"))
    amps = collect(0:Float64(dr["amp_step"]):Float64(dr["amp_max"]))
    c.spec.reps[e] isa Charge || throw(ArgumentError("model $e with Charge(ncut, nlevels)"))
    here = local_model(c.device, e, resolve(c.device, c.op), c.spec.reps[e]).params
    ngs = haskey(sw, "ng") ? axis(sw["ng"], "[sweep] ng") : [here[:ng]]
    ratios = haskey(sw, "ej_ec_ratio") ? axis(sw["ej_ec_ratio"], "[sweep] ej_ec_ratio") : [here[:Ej] / here[:Ec]]
    return (; c, sw, e, f_d, refs, amps, here, ngs, ratios)
end

function run_case(dir)
    (; c, sw, e, f_d, refs, amps, here, ngs, ratios) = read_case(dir)
    only1 = ModelSpec(Dict(e => c.spec.reps[e]))
    n = c.spec.reps[e].nlevels
    # The states near the top of the cosine well are what the drive reaches first.
    bound = ceil(Int, sqrt(8 * maximum(ratios)) - 1)
    n < bound && @warn "the model keeps $n levels but the well holds about $bound; resonances with the missing ones do not show"

    key = element(c.device, e).type == "transmon" ? :Ej : :Ej_max
    size5 = (length(amps), n, length(ngs), length(ratios), length(refs))
    quasi, theta = zeros(size5), zeros(size5)
    f01, stark = zeros(length(ngs), length(ratios)), zeros(length(amps), length(ngs), length(ratios))
    for (m, ngv) in enumerate(ngs), (k, ratio) in enumerate(ratios)
        d = haskey(sw, "ej_ec_ratio") ? with_params(c.device, Dict((e, key) => Param(Fixed(ratio * here[:Ec]), :freq; source = "swept"))) : c.device
        sys = assemble(d, at_point(c.op, e; ng = ngv), only1)
        b = floquet_basis(sys.H0, sys.locals[e].Q, f_d, amps)
        id = Matrix{ComplexF64}(I, n, n)
        for (j, ref) in enumerate(refs)
            l = track(b, id; reference = ref)
            theta[:, :, m, k, j] = hybridization(b, id, l; reference = ref)
            quasi[:, :, m, k, j] = [b.quasi[i, l[i, s]] for i in eachindex(amps), s in 1:n]
        end
        w = f01[m, k] = sys.locals[e].E[2]
        abs(f_d - w) < 0.05w && @warn "the drive is within 5% of f01 at Ej/Ec = $ratio: it drives 0-1 directly, and the Stark axis diverges"
        stark[:, m, k] = @. amps^2 * f_d^2 / (8 * (f_d^2 - w^2)^2)          # Eq. S37
    end
    out = write_result(results_path(c), case_provenance(c), Dict(
        "amp" => (amps, "GHz"), "ng" => (ngs, ""), "ej_ec_ratio" => (ratios, ""), "reference" => (refs, ""),
        "quasienergy" => (quasi, "GHz"), "theta" => (theta, ""), "f01" => (f01, "GHz"),       # amp x mode x ng x ratio x reference
        "stark_ratio" => (stark, "")); attrs = Dict("f_drive" => f_d, "Ec" => here[:Ec]))
    println("floquet_hybridization: $(length(ngs)) ng x $(length(ratios)) Ej/Ec x $(length(amps)) amplitudes -> ", out)
    return out
end

end # module FloquetHybridization
