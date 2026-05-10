$p = "d:\github\SCQ.jl\MIST\run_mist.ipynb"
$bytes = [System.IO.File]::ReadAllBytes($p)
$t = [System.Text.Encoding]::UTF8.GetString($bytes)

$pairs = @(
  @("    `"1. **Stage A** ??per-``n_g`` Floquet spectrum + tracked modes (``floquet.h5``).\n`",",
    "    `"1. **Floquet basis** -- per-``n_g`` Floquet spectrum + tracked modes (``floquet.h5``).\n`","),
  @("    `"2. **Stage B/C** ??per-point lab-frame ``sesolve``, projection onto Floquet\n`",",
    "    `"2. **Projection sweep** -- per-point lab-frame ``sesolve``, projection onto Floquet\n`","),
  @("    `"``run_mist_task`` chains Stage A ??Stage B. The ``overwrite_policy`` from the\n`",",
    "    `"``run_mist_task`` chains the Floquet basis -> projection sweep. The ``overwrite_policy`` from the\n`",")
)

foreach ($pair in $pairs) {
    $old = $pair[0]; $new = $pair[1]
    if (-not $t.Contains($old)) { Write-Error "not found: $($old.Substring(0,40))"; continue }
    $t = $t.Replace($old, $new)
    Write-Host "replaced"
}

[System.IO.File]::WriteAllBytes($p, [System.Text.Encoding]::UTF8.GetBytes($t))
