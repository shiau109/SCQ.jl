import json
p = r'MIST\se_sweep.ipynb'
d = json.load(open(p, encoding='utf-8'))

# Find cells by id suffix
def find_idx(suffix):
    for i, c in enumerate(d['cells']):
        if c.get('id', '').endswith(suffix):
            return i
    return None

# Cell: Part 2 intro markdown
i_intro = find_idx('68b1b87b')
d['cells'][i_intro]['source'] = [
    "---\n",
    "## Part 2: Load & Re-plot\n",
    "Re-generate heatmaps from saved `.h5` files. The 4D arrays are reduced to 2D for\n",
    "heatmaps via final-time slice or time-average.\n",
    "\n",
    "Files now always contain only the Floquet analyzer (`pops_floquet_init0/1`).\n",
    "The `reference` attribute records whether the modes were tracked with\n",
    "`adiabatic` or `bare` style.\n",
    "\n",
    "### 2.0 User Input\n",
    "Set `filename_h5` and pick the time-reduction (`\"avg\"` or `\"final\"`)."
]

# Cell: Part 2 user input — drop analyzer_filter
i_input = find_idx('f23fd369')
d['cells'][i_input]['source'] = [
    "# User Input \u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\n",
    "filename_h5     = \"se_sweep_paper_q1_square_ng101_A41_nc30_ne12.h5\"\n",
    "reduction       = \"avg\"          # \"avg\" (time-average) or \"final\" (last time step)\n",
    "avg_interval    = (0.0, 4000.0)  # (t_start, t_end) ns \u2014 only used when reduction == \"avg\""
]
d['cells'][i_input]['outputs'] = []
d['cells'][i_input]['execution_count'] = None

# Cell: Load & plot population heatmaps (drop multi-analyzer logic)
i_load = find_idx('615e5571')
d['cells'][i_load]['source'] = [
    "using HDF5\n",
    "using Statistics\n",
    "\n",
    "h5open(filename_h5, \"r\") do file\n",
    "    haskey(file, \"pops_floquet_init0\") ||\n",
    "        error(\"pops_floquet_init0 not found in $filename_h5\")\n",
    "    global ng_list_loaded = read(file, \"ng_list\")\n",
    "    global A_list_loaded  = read(file, \"A_list\")\n",
    "    global t_list_loaded  = read(file, \"t_list\")\n",
    "    global kappa_loaded   = read(file, \"kappa\")\n",
    "    global reference_loaded = haskey(file, \"reference\") ? read(file, \"reference\") : \"unknown\"\n",
    "    global photon_axis = (2.0 .* A_list_loaded ./ kappa_loaded).^2\n",
    "end\n",
    "\n",
    "println(\"reference (mode-tracking style): $reference_loaded\")\n",
    "\n",
    "if reduction == \"avg\"\n",
    "    t_mask = (t_list_loaded .>= avg_interval[1]) .& (t_list_loaded .<= avg_interval[2])\n",
    "    any(t_mask) || error(\"avg_interval=$avg_interval contains no points in t_list (range $(extrema(t_list_loaded)))\")\n",
    "    println(\"Averaging over $(count(t_mask)) time points in interval $avg_interval ns\")\n",
    "end\n",
    "reduce_t(arr) = reduction == \"final\" ? arr[:, :, end, :] :\n",
    "                                       dropdims(mean(arr[:, :, t_mask, :], dims=3), dims=3)\n",
    "\n",
    "pops0_3d, pops1_3d = h5open(filename_h5, \"r\") do file\n",
    "    p0_4d = read(file, \"pops_floquet_init0\")\n",
    "    p1_4d = read(file, \"pops_floquet_init1\")\n",
    "    (reduce_t(p0_4d), reduce_t(p1_4d))\n",
    "end\n",
    "\n",
    "# Population of mode 0 when init |0\u27e9, mode 1 when init |1\u27e9\n",
    "final_pop_0 = pops0_3d[:, :, 1]\n",
    "final_pop_1 = pops1_3d[:, :, 2]\n",
    "\n",
    "fig1 = Figure(size=(900, 400))\n",
    "ax1 = Axis(fig1[1, 1], xlabel=\"Charge Offset ng\", ylabel=\"Photon number\",\n",
    "           title=\"|0\u27e9 Population (floquet/$reference_loaded, $reduction)\")\n",
    "hm1 = heatmap!(ax1, ng_list_loaded, photon_axis, final_pop_0, colormap=:viridis)\n",
    "Colorbar(fig1[1, 2], hm1)\n",
    "\n",
    "ax2 = Axis(fig1[1, 3], xlabel=\"Charge Offset ng\", ylabel=\"Photon number\",\n",
    "           title=\"|1\u27e9 Population (floquet/$reference_loaded, $reduction)\")\n",
    "hm2 = heatmap!(ax2, ng_list_loaded, photon_axis, final_pop_1, colormap=:plasma)\n",
    "Colorbar(fig1[1, 4], hm2)\n",
    "\n",
    "display(fig1)\n",
    "save(\"population_map_floquet_$(reduction).pdf\", fig1)\n",
    "println(\"Figure saved to: population_map_floquet_$(reduction).pdf\")"
]
d['cells'][i_load]['outputs'] = []
d['cells'][i_load]['execution_count'] = None

# Cell: outlier full
i_outlier_full = find_idx('934da807')
d['cells'][i_outlier_full]['source'] = [
    "# Outlier from init |1\u27e9: leakage out of {mode 0, mode 1}\n",
    "outlier = 1.0 .- (pops1_3d[:, :, 1] .+ pops1_3d[:, :, 2])\n",
    "\n",
    "fig2 = Figure(size=(700, 400))\n",
    "ax1 = Axis(fig2[1, 1], xlabel=\"Charge Offset ng\", ylabel=\"Photon number\",\n",
    "    xticklabelsize = 18, yticklabelsize = 18,\n",
    "    xlabelsize = 22, ylabelsize = 22,\n",
    "    title = \"Outlier (init |1\u27e9, floquet/$reference_loaded, $reduction)\")\n",
    "hm1 = heatmap!(ax1, ng_list_loaded, photon_axis,\n",
    "               log10.(abs.(outlier)),\n",
    "               colormap=:viridis, colorrange=(-3, 0))\n",
    "Colorbar(fig2[1, 2], hm1, label=\"log\u2081\u2080(P_outlier)\", labelsize=22, ticklabelsize=18)\n",
    "vlines!(ax1, 0.25, color=:white, linewidth=2, linestyle=:dash)\n",
    "xlims!(ax1, 0, 0.5)\n",
    "\n",
    "filename_pdf = \"outlier_map_full_floquet.pdf\"\n",
    "save(filename_pdf, fig2)\n",
    "display(fig2)\n",
    "println(\"Figure saved to: \", filename_pdf)"
]
d['cells'][i_outlier_full]['outputs'] = []
d['cells'][i_outlier_full]['execution_count'] = None

# Cell: parity-switch mirror
i_parity = find_idx('3c2386c8')
d['cells'][i_parity]['source'] = [
    "outlier = 1.0 .- (pops1_3d[:, :, 1] .+ pops1_3d[:, :, 2])\n",
    "parity_switch_mirror = (outlier + reverse(outlier, dims=1)) / 2\n",
    "\n",
    "fig2 = Figure(size=(600, 400))\n",
    "ax1 = Axis(fig2[1, 1], xlabel=\"Charge Offset ng\", ylabel=\"Photon number\",\n",
    "    xticklabelsize = 18, yticklabelsize = 18,\n",
    "    xlabelsize = 22, ylabelsize = 22,\n",
    "    title = \"floquet/$reference_loaded ($reduction)\")\n",
    "hm1 = heatmap!(ax1, ng_list_loaded, photon_axis,\n",
    "               log10.(abs.(parity_switch_mirror)),\n",
    "               colormap=:viridis, colorrange=(-3, 0))\n",
    "Colorbar(fig2[1, 2], hm1, label=\"log\u2081\u2080(P_outlier)\", labelsize=22, ticklabelsize=18)\n",
    "xlims!(ax1, 0, 0.25)\n",
    "\n",
    "filename_pdf = \"outlier_map_floquet.pdf\"\n",
    "save(filename_pdf, fig2)\n",
    "display(fig2)\n",
    "println(\"Figure saved to: \", filename_pdf)"
]
d['cells'][i_parity]['outputs'] = []
d['cells'][i_parity]['execution_count'] = None

# Cell: |0> not-prepared
i_np0 = find_idx('384b7979')
d['cells'][i_np0]['source'] = [
    "# Per-init-state \"not prepared\" probability for |0\u27e9 prepared:\n",
    "# left = time-reduced (avg or final per `reduction`), right = final time slice.\n",
    "pops0_final, pops1_final = h5open(filename_h5, \"r\") do file\n",
    "    p0_4d = read(file, \"pops_floquet_init0\")\n",
    "    p1_4d = read(file, \"pops_floquet_init1\")\n",
    "    (p0_4d[:, :, end, :], p1_4d[:, :, end, :])\n",
    "end\n",
    "\n",
    "np0_avg   = 1.0 .- pops0_3d[:,    :, 1]\n",
    "np0_final = 1.0 .- pops0_final[:, :, 1]\n",
    "\n",
    "data0_avg   = abs.((np0_avg   + reverse(np0_avg,   dims=1)) / 2)\n",
    "data0_final = abs.((np0_final + reverse(np0_final, dims=1)) / 2)\n",
    "\n",
    "fig0 = Figure(size=(1200, 400))\n",
    "ax0a = Axis(fig0[1, 1], xlabel=\"Charge Offset ng\", ylabel=\"Photon number\",\n",
    "            title=\"1 \u2212 P(|0\u27e9 init, mode 0) [floquet/$reference_loaded, $reduction]\")\n",
    "hm0a = heatmap!(ax0a, ng_list_loaded, photon_axis,\n",
    "                data0_avg,\n",
    "                colormap=:viridis, colorrange=(0.0, 0.5))\n",
    "Colorbar(fig0[1, 2], hm0a)\n",
    "xlims!(ax0a, 0, 0.25)\n",
    "\n",
    "ax0b = Axis(fig0[1, 3], xlabel=\"Charge Offset ng\", ylabel=\"Photon number\",\n",
    "            title=\"1 \u2212 P(|0\u27e9 init, mode 0) [floquet/$reference_loaded, final]\")\n",
    "hm0b = heatmap!(ax0b, ng_list_loaded, photon_axis,\n",
    "                data0_final,\n",
    "                colormap=:viridis, colorrange=(0.0, 0.5))\n",
    "Colorbar(fig0[1, 4], hm0b)\n",
    "xlims!(ax0b, 0, 0.25)\n",
    "\n",
    "display(fig0)\n",
    "\n",
    "out0 = \"plot_data_fig0_floquet_$(reduction).h5\"\n",
    "h5open(out0, \"w\") do f\n",
    "    write(f, \"ng_list\",       ng_list_loaded)\n",
    "    write(f, \"photon_axis\",   photon_axis)\n",
    "    write(f, \"data0_avg\",     data0_avg)\n",
    "    write(f, \"data0_final\",   data0_final)\n",
    "    attrs(f)[\"analyzer\"]  = \"floquet\"\n",
    "    attrs(f)[\"reference\"] = reference_loaded\n",
    "    attrs(f)[\"reduction\"] = reduction\n",
    "    attrs(f)[\"source_h5\"] = filename_h5\n",
    "end\n",
    "println(\"Plot data saved to: $out0\")"
]
d['cells'][i_np0]['outputs'] = []
d['cells'][i_np0]['execution_count'] = None

# Cell: |1> not-prepared
i_np1 = find_idx('977aa96c')
d['cells'][i_np1]['source'] = [
    "# |1\u27e9 prepared: left = time-reduced, right = final time slice.\n",
    "np1_avg   = 1.0 .- pops1_3d[:,    :, 2]\n",
    "np1_final = 1.0 .- pops1_final[:, :, 2]\n",
    "\n",
    "data1_avg   = abs.((np1_avg   + reverse(np1_avg,   dims=1)) / 2)\n",
    "data1_final = abs.((np1_final + reverse(np1_final, dims=1)) / 2)\n",
    "\n",
    "fig1 = Figure(size=(1200, 400))\n",
    "ax1a = Axis(fig1[1, 1], xlabel=\"Charge Offset ng\", ylabel=\"Photon number\",\n",
    "            title=\"1 \u2212 P(|1\u27e9 init, mode 1) [floquet/$reference_loaded, $reduction]\")\n",
    "hm1a = heatmap!(ax1a, ng_list_loaded, photon_axis,\n",
    "                data1_avg,\n",
    "                colormap=:viridis, colorrange=(0.0, 0.5))\n",
    "Colorbar(fig1[1, 2], hm1a)\n",
    "xlims!(ax1a, 0, 0.25)\n",
    "\n",
    "ax1b = Axis(fig1[1, 3], xlabel=\"Charge Offset ng\", ylabel=\"Photon number\",\n",
    "            title=\"1 \u2212 P(|1\u27e9 init, mode 1) [floquet/$reference_loaded, final]\")\n",
    "hm1b = heatmap!(ax1b, ng_list_loaded, photon_axis,\n",
    "                data1_final,\n",
    "                colormap=:viridis, colorrange=(0.0, 0.5))\n",
    "Colorbar(fig1[1, 4], hm1b)\n",
    "xlims!(ax1b, 0, 0.25)\n",
    "\n",
    "display(fig1)\n",
    "\n",
    "out1 = \"plot_data_fig1_floquet_$(reduction).h5\"\n",
    "h5open(out1, \"w\") do f\n",
    "    write(f, \"ng_list\",       ng_list_loaded)\n",
    "    write(f, \"photon_axis\",   photon_axis)\n",
    "    write(f, \"data1_avg\",     data1_avg)\n",
    "    write(f, \"data1_final\",   data1_final)\n",
    "    attrs(f)[\"analyzer\"]  = \"floquet\"\n",
    "    attrs(f)[\"reference\"] = reference_loaded\n",
    "    attrs(f)[\"reduction\"] = reduction\n",
    "    attrs(f)[\"source_h5\"] = filename_h5\n",
    "end\n",
    "println(\"Plot data saved to: $out1\")"
]
d['cells'][i_np1]['outputs'] = []
d['cells'][i_np1]['execution_count'] = None

json.dump(d, open(p, 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
print("OK")
