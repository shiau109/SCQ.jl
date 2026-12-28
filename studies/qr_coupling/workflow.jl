# Static coupling of a transmon and a resonator: the dressed level |q,0> against the bare one, the
# resonator frequency for every transmon level, and how it changes with the photon number.

module QRCoupling

using SCQ

function read_case(dir)
    c = open_case(dir; sections = ("pair",))
    p = section(c, "pair"; required = ("qubit", "resonator"), optional = ("photons",))
    q, r = task_element(c, p["qubit"], "[pair] qubit"), task_element(c, p["resonator"], "[pair] resonator")
    return (; c, q, r, N = Int(get(p, "photons", 3)))
end

function run_case(dir)
    (; c, q, r, N) = read_case(dir)
    sp = diagonalize(assemble(c.device, c.op, c.spec))
    nq = length(sp.sys.locals[q])
    # NaN where the level has no name (near an avoided crossing)
    E(i, n) = try
        dressed_energy(sp, Dict(q => i, r => n))
    catch err
        err isa AmbiguousLabel ? NaN : rethrow()
    end
    full = [E(i, n) for i in 0:nq-1, n in 0:N]
    out = write_result(results_path(c), case_provenance(c), Dict(
        "level" => (collect(0:nq-1), ""), "photons" => (collect(0:N), ""),
        "bare" => (sp.sys.locals[q].E, "GHz"), "dressed" => (full, "GHz"),
        "resonator_step" => (full[:, 2:end] .- full[:, 1:end-1], "GHz"));
        attrs = Dict("f_bare" => nominal(c.device, r, :f)))
    println("qr_coupling: f_r(|0>) = ", full[1, 2] - full[1, 1], " GHz, chi = ",
            (full[1, 2] - full[1, 1] - full[2, 2] + full[2, 1]) / 2 * 1e6, " kHz -> ", out)
    return out
end

end # module QRCoupling
