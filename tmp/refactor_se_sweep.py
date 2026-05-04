"""Refactor MIST/se_sweep.ipynb Part 1 into a function + driver loop over task_files."""
import json, copy, pathlib

path = pathlib.Path(r'd:\github\SCQ.jl\MIST\se_sweep.ipynb')
nb = json.loads(path.read_text(encoding='utf-8'))

def src_lines(s: str):
    # Jupyter convention: list of lines, each ending with '\n' except possibly the last.
    lines = s.split('\n')
    return [l + '\n' for l in lines[:-1]] + ([lines[-1]] if lines[-1] else [])

def find_idx(cid):
    for i, c in enumerate(nb['cells']):
        if c.get('id') == cid:
            return i
    raise KeyError(cid)

# --- 1. User Input cell (id=d66e325f) ---
user_input_src = '''# User Input ──────────────────────────────────────────────────────
device_file = "../devices_config/paper_q1.toml"
task_files  = [
    "task_config/paper_q1.toml",
    # add more task TOMLs here to run them sequentially
]
'''
nb['cells'][find_idx('d66e325f')]['source'] = src_lines(user_input_src)

# --- 2. Replace cell id=2b8b46b2 with the full run_sweep function ---
run_sweep_src = '''# Define run_sweep(device_file, task_file): one full Part-1 pipeline
# (load config -> build system -> sweep -> save .h5). Wrapping everything in a
# function keeps each task run isolated so large 4D arrays from a previous run
# can be garbage-collected before the next one starts.

using Base.Threads
using HDF5
using Dates

function run_sweep(device_file::AbstractString, task_file::AbstractString)
    println("\\n========== Running task: $task_file ==========")

    # --- 1.2 Load Config & Build System ---
    cfg_mist = load_mist_config(device_file, task_file)
    cfg_ro   = load_readout_config(device_file, task_file)
    print_device_config(load_device_config(device_file))

    t_params  = TransmonPhyParams(; cfg_mist.qubit.physicsParams...)
    t_sim     = TransmonSimParams(; cfg_mist.qubit.simParams...)
    res       = ResonatorPhyParams(; cfg_mist.resonator.physicsParams...)
    wg        = ResonatorWaveguidePhyParams(; cfg_mist.waveguide.physicsParams...)
    coupling  = TransmonResonatorPhyParams(; cfg_mist.coupling.physicsParams...)
    drive     = DrivingPhyParams(; cfg_mist.drive.physicsParams...)

    method            = cfg_mist.mist.method
    reference         = lowercase(String(cfg_mist.mist.reference))
    reference in ("bare", "adiabatic", "both") ||
        error("[MIST].reference must be \\"bare\\", \\"adiabatic\\", or \\"both\\"; got \\"$reference\\"")
    do_floquet   = reference in ("bare", "both")
    do_adiabatic = reference in ("adiabatic", "both")
    stop_time         = cfg_mist.time.stop_time
    period_multiplier = cfg_mist.time.period_multiplier
    ng_length         = cfg_mist.sweep.ng_length
    A_length          = cfg_mist.sweep.A_length
    photon_max        = cfg_mist.sweep.photon_max
    a_max             = photon_to_resonator_drive_amp(photon_max, wg)

    use_pulse = cfg_ro.pulse !== nothing
    pulse     = use_pulse ? PulseShapeParams(; cfg_ro.pulse...) : nothing

    println("reference: $reference  (do_floquet=$do_floquet, do_adiabatic=$do_adiabatic)")
    println("use_pulse: $use_pulse")
    println("Ec = $(t_params.Ec) GHz, Ej/Ec = $(t_params.Ej/t_params.Ec)")
    println("ω_d = $(drive.omega_d) GHz, g = $(coupling.g) GHz")
    println("Sweep: ng_length=$ng_length, A_length=$A_length, photon_max=$photon_max")
    println("stop_time = $stop_time ns")

    # --- 1.3 Define Sweep Range & Build α(t) ---
    ng_list = range(0.0, 0.5, length=ng_length)
    A_list  = range(0.0, a_max, length=A_length)
    T_period = 2π / drive.omega_d
    t_list = range(0, step=T_period * period_multiplier, stop=stop_time)
    n_times = length(t_list)
    println("n_times = $n_times")

    n_states = t_sim.n_energy_cut
    ψ_bare = [basis(n_states, i-1) for i in 1:n_states]

    alpha_g_list = Vector{Function}(undef, length(A_list))
    alpha_e_list = Vector{Function}(undef, length(A_list))
    photon_pulse_end_g = zeros(length(A_list))
    photon_pulse_end_e = zeros(length(A_list))

    if use_pulse
        X_eff = coupling.X_eff
        res_g = ResonatorPhyParams(omega = res.omega)
        res_e = ResonatorPhyParams(omega = res.omega - 2 * X_eff)
    end

    for j in 1:length(A_list)
        drive_j = DrivingPhyParams(omega_d=drive.omega_d, amplitude=A_list[j])
        if use_pulse
            L_g = shaped_readout_field(res_g, wg, drive_j, pulse)
            L_e = shaped_readout_field(res_e, wg, drive_j, pulse)
            alpha_g_list[j] = make_alpha_interp(L_g)
            alpha_e_list[j] = make_alpha_interp(L_e)
            photon_pulse_end_g[j] = L_g.n[end]
            photon_pulse_end_e[j] = L_e.n[end]
        else
            αc = let d = drive_j; t -> coherent_resonator_field(res, wg, d, t); end
            alpha_g_list[j] = αc
            alpha_e_list[j] = αc
            ne = abs2(αc(stop_time))
            photon_pulse_end_g[j] = ne
            photon_pulse_end_e[j] = ne
        end
    end
    println("Built α(t) closures for $(length(A_list)) amplitudes (use_pulse = $use_pulse)")

    # --- 1.4 Run 2D Sweep ---
    println("Starting 2D Sweep — reference = $reference")
    println("  do_floquet=$do_floquet, do_adiabatic=$do_adiabatic")
    println("Using $(Threads.nthreads()) threads for parallel computation")

    n_modes = n_states
    pops_floquet_init0   = do_floquet   ? zeros(Float64, ng_length, A_length, n_times, n_modes) : nothing
    pops_floquet_init1   = do_floquet   ? zeros(Float64, ng_length, A_length, n_times, n_modes) : nothing
    pops_adiabatic_init0 = do_adiabatic ? zeros(Float64, ng_length, A_length, n_times, n_modes) : nothing
    pops_adiabatic_init1 = do_adiabatic ? zeros(Float64, ng_length, A_length, n_times, n_modes) : nothing

    if do_floquet
        coeff_step    = cfg_mist.mist.coeff_step
        max_drive_amp = photon_to_drive_coeff(photon_max, coupling.g)
        amp_d_grid    = range(0, step=coeff_step, stop=max_drive_amp)
        println("Linear amp_d_grid: $(length(amp_d_grid)) points, range $(extrema(amp_d_grid))")
    else
        amp_d_grid = nothing
    end

    start_time = time()
    total_iterations = ng_length * A_length
    completed = 0

    for i in 1:ng_length
        ng_val = ng_list[i]
        t_params_i = TransmonPhyParams(Ec=t_params.Ec, Ej=t_params.Ej, ng=ng_val)
        H_static, n_charge, _ = build_transmon_hamiltonian(t_params_i, t_sim)

        tracked_modes_i = nothing
        if do_floquet
            mapping_i, _, _, _, _ = propagator_bare_mapping(H_static, n_charge, drive.omega_d)
            _, tracked_modes_i, _ = propagator_track_spectrum(
                H_static, n_charge, drive.omega_d, amp_d_grid, mapping_i)
        end

        Threads.@threads for j in 1:length(A_list)
            A = A_list[j]
            drive_j = DrivingPhyParams(omega_d=drive.omega_d, amplitude=A)
            αg = alpha_g_list[j]
            αe = alpha_e_list[j]

            sol0 = lab_frame_simulation(H_static, n_charge, ψ_bare[1], t_list, coupling, drive_j, αg)
            if do_floquet
                pf0 = analyze_floquet_evolution(sol0, drive_j, tracked_modes_i, amp_d_grid, coupling, αg)
                pops_floquet_init0[i, j, :, :] = pf0
            end
            if do_adiabatic
                pa0 = analyze_adiabatic_evolution(sol0, H_static, n_charge, coupling, drive_j, αg)
                pops_adiabatic_init0[i, j, :, :] = pa0
            end

            sol1 = lab_frame_simulation(H_static, n_charge, ψ_bare[2], t_list, coupling, drive_j, αe)
            if do_floquet
                pf1 = analyze_floquet_evolution(sol1, drive_j, tracked_modes_i, amp_d_grid, coupling, αe)
                pops_floquet_init1[i, j, :, :] = pf1
            end
            if do_adiabatic
                pa1 = analyze_adiabatic_evolution(sol1, H_static, n_charge, coupling, drive_j, αe)
                pops_adiabatic_init1[i, j, :, :] = pa1
            end
        end

        completed += length(A_list)
        elapsed = time() - start_time
        progress = completed / total_iterations
        eta = elapsed / progress - elapsed
        print("\\rProgress: $(round(progress*100, digits=1))% ")
        print("($(completed)/$(total_iterations)) ")
        print("Elapsed: $(round(elapsed, digits=1))s ")
        print("ETA: $(round(eta, digits=1))s")
        print(" | Completed ng=$(round(ng_val, digits=3))")
        flush(stdout)
    end
    println("\\nSweep Complete!")

    # --- 1.5 Save Results ---
    task_tag    = splitext(basename(task_file))[1]
    filename_h5 = "se_sweep_$(task_tag)_ng$(ng_length)_A$(A_length)_nc$(t_sim.n_charge_cut)_ne$(n_states).h5"

    h5open(filename_h5, "w") do file
        if do_floquet
            write(file, "pops_floquet_init0", pops_floquet_init0)
            write(file, "pops_floquet_init1", pops_floquet_init1)
        end
        if do_adiabatic
            write(file, "pops_adiabatic_init0", pops_adiabatic_init0)
            write(file, "pops_adiabatic_init1", pops_adiabatic_init1)
        end
        write(file, "ng_list", collect(ng_list))
        write(file, "A_list",  collect(A_list))
        write(file, "t_list",  collect(t_list))
        write(file, "photon_pulse_end_g", photon_pulse_end_g)
        write(file, "photon_pulse_end_e", photon_pulse_end_e)
        write(file, "Ec", t_params.Ec)
        write(file, "Ej", t_params.Ej)
        write(file, "omega_d", drive.omega_d)
        write(file, "kappa", wg.kappa_c)
        write(file, "g", coupling.g)
        write(file, "X_eff", coupling.X_eff)
        write(file, "n_charge_cut", t_sim.n_charge_cut)
        write(file, "reference", reference)

        attrs(file)["description"]   = "2D sweep: ng x A x time x mode populations. Analyzers stored: $(reference). Both init states |0> and |1>."
        attrs(file)["ng_range"]      = "$(ng_list[1]) to $(ng_list[end])"
        attrs(file)["A_range_GHz"]   = "$(A_list[1]/(2π)) to $(A_list[end]/(2π))"
        attrs(file)["method_config"] = method
        attrs(file)["reference"]     = reference
        attrs(file)["use_pulse"]     = string(use_pulse)
        attrs(file)["task_file"]     = task_file
        attrs(file)["date_created"]  = string(now())
    end

    println("Results saved to: ", filename_h5)
    println("File size: ", round(stat(filename_h5).size / 1024^2, digits=2), " MB")
    return filename_h5
end
'''
nb['cells'][find_idx('2b8b46b2')]['source'] = src_lines(run_sweep_src)
nb['cells'][find_idx('2b8b46b2')]['outputs'] = []
nb['cells'][find_idx('2b8b46b2')]['execution_count'] = None

# --- 3. Replace last Part-1 code cell (id=a19d628f, was the Save cell) with the driver loop ---
driver_src = '''# Driver: run all task files sequentially (one full sweep per task)
saved_files = String[]
for tf in task_files
    push!(saved_files, run_sweep(device_file, tf))
    GC.gc()  # free 4D arrays before the next task
end
println("\\nAll tasks complete. Files: ", saved_files)
'''
nb['cells'][find_idx('a19d628f')]['source'] = src_lines(driver_src)
nb['cells'][find_idx('a19d628f')]['outputs'] = []
nb['cells'][find_idx('a19d628f')]['execution_count'] = None

# --- 4. Remove now-redundant code cells: 1600039e (build structs), 1b347a13 (sweep range), 626cfa5a (run sweep) ---
to_remove = {'1600039e', '1b347a13', '626cfa5a'}
nb['cells'] = [c for c in nb['cells'] if c.get('id') not in to_remove]

# --- 5. Update markdown headers to reflect new layout ---
# 88d94d68: "1.2 Load Config & Build System" -> describe function definition
md_func = '''### 1.2 Define `run_sweep(device_file, task_file)`

Wraps the full Part-1 pipeline (load config → build system → sweep → save `.h5`)
into a single function so multiple task TOMLs can be run sequentially. Each
call is fully isolated; large 4D population arrays are freed between runs.

`load_mist_config` parses qubit/resonator/coupling/drive/MIST/time/sweep;
`load_readout_config` re-parses the same TOML and pulls out the optional
`[readout]` section. When `[readout]` is absent, `cfg_ro.pulse === nothing`
and the function falls back to a constant `coherent_resonator_field` drive.

Output filename is tagged with the task TOML basename, so multiple tasks do
not overwrite each other's `.h5`.
'''
nb['cells'][find_idx('88d94d68')]['source'] = src_lines(md_func)

# 2bb1fd56 (### 1.3 ...) and 7b2d9377 (### 1.4 ...) and e6c6241a (### 1.5 ...) are now obsolete
to_remove_md = {'2bb1fd56', '7b2d9377', 'e6c6241a'}
nb['cells'] = [c for c in nb['cells'] if c.get('id') not in to_remove_md]

# Insert a new markdown cell before the driver cell explaining it
driver_idx = find_idx('a19d628f')
new_md = {
    'cell_type': 'markdown',
    'id': 'driver-md-001',
    'metadata': {},
    'source': src_lines('### 1.3 Run All Tasks Sequentially\n\nLoops over `task_files` and calls `run_sweep` for each. Each task writes its own `.h5` (filename includes the task TOML basename).\n'),
}
nb['cells'].insert(driver_idx, new_md)

path.write_text(json.dumps(nb, indent=1, ensure_ascii=False), encoding='utf-8')
print("Done. Cells now:", len(nb['cells']))
for i, c in enumerate(nb['cells']):
    print(i+1, c['cell_type'], c.get('id'))
