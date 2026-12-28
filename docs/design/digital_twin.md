# Digital twin architecture

Status: design agreed with the user on 2026-12-09; build steps 1 to 5 of sec. 12
done on 2026-12-13 (branch `feature/digital-twin`). The code before the twin is
SCQ.jl `712a1b3`. Its task files and device files are not supported; MIST result
files from that time can still be read.

---

## 1. Goal and the one idea

SCQ.jl becomes the framework behind a digital twin of each chip. One model
serves two directions:

- **forward (design):** a person enters parameters (design values, EM results,
  fab numbers), and the model predicts observables and dynamics;
- **inverse (characterization):** measured observables go in, and the
  parameters come out.

The one idea: **design values are a prior, measurements are evidence, and the
twin is the current best estimate of the parameters, kept as immutable
versions.** The two directions differ only in where the parameters come from.
The device, the models, the observables and the dynamics are shared.

Principles:

1. **One forward model.** `predict(twin, observable, target; at, spec)`.
   Inversion is an optimization over `predict`. There is no inverse formula
   anywhere (for example, `Ec = -alpha` is off by about 10%; see sec. 8).
2. **Every parameter carries a belief** (fixed, gaussian or interval), a source
   and a scope. An uncertain parameter such as `ng` is not a special case. It is
   a parameter whose belief the data cannot narrow.
3. **Four things are kept apart:**
   - what the chip is (`Device`);
   - how it is operated (`OpPoint` and the control lines);
   - how it is approximated (`ModelSpec`);
   - what is looked at (`Observable`).
4. **Versions are immutable.** Every calibration writes a new, complete
   version. Every simulation result records the version hash and the
   model-spec hash it ran with.
5. **Nothing collapses an uncertain parameter silently.** A parameter whose
   belief is an interval has no nominal value. Something must handle it
   explicitly:
   - the operating point fixes it,
   - a sweep scans it, or
   - inference profiles or marginalizes it.

---

## 2. Languages and repositories

Code is split by its role, not by its size.

| Role | Language | Home |
|---|---|---|
| acquisition, instruments | Python | SCQO, on RCCI_2F |
| one dataset -> observables (phenomenological fits) | Python | scqat (estimators, tools) |
| layout, EM | Python | scQubits-designs (`D:\project\scq_design`) |
| the twin: device, models, observables, inference, dynamics, versions | Julia | SCQ.jl |
| reports, theory-vs-data figures, report-scale exploration | Python | scq-reports |

Rules:

- **A twin prediction has one implementation, in SCQ.jl, whatever its size.**
  For example, f01 from (Ec, Ej) is a small computation. If a report
  re-implements it in numpy, the twin ends up with two models that drift
  apart. scqat's `fit_transmon_freq_flux` is in that situation today: it uses
  `sqrt(8 Ec Ej) - Ec` with Ec fixed at 0.2 GHz.
- **Inference is in Julia.** It calls the forward model thousands of times, and
  crossing a language boundary inside that loop is slow and fragile.
- **The languages meet only through files:**
  - TOML for the twin and the records;
  - HDF5 for results, with unit attributes;
  - netCDF for simulated datasets that scqat reads.

  Neither core uses PyCall, PythonCall or juliacall.
- **The scqat importer (`metadata.json` -> records) is in Julia.** Its mapping
  table must agree with the observable definitions, and those live in SCQ.jl.
- **Report-scale Python models in scq-reports stay** for exploration that does
  not feed the twin. A report that shows a twin prediction reads it from
  SCQ.jl output (a twin version plus a result file). This is the same way
  reports already copy EM numbers from scQubits-designs.
- **Proposed addition to scq-reports' "What goes where"** (not made from here;
  that repo has its own rules): a model that becomes part of the twin's
  forward model moves to SCQ.jl `Observables`, whatever its size.

---

## 3. Concepts

### 3.1 Param and belief

```
Param(belief, kind, source, scope)
  belief : Fixed(v) | Gaussian(mean, sigma) | Interval(lo, hi)
  kind   : unit kind (sec. 4)
  source : free text, e.g. "EM:<path>@<commit>", "Rn:W12", "calib:v0005", "assumed"
  scope  : :chip | :cooldown
```

`nominal(Fixed(v)) = v` and `nominal(Gaussian(m, s)) = m`. `nominal(Interval)`
throws an error (principle 5).

Scope says when a parameter must be calibrated again:

- `:chip` parameters (Ec, Ej_max, coupling g) are shared across cooldowns;
- `:cooldown` parameters (flux offset, ng, T1, flux-line coefficients) are
  calibrated again after every cooldown.

Records from several cooldowns can jointly constrain the chip-scope parameters.

### 3.2 Device

A device is elements (nodes), couplings (edges) and controls (maps from
instrument units to physical units). It holds physical elements only. Three
things are never part of a device:

- truncation;
- representation;
- the operating point.

### 3.3 OpPoint

An OpPoint says how the chip is operated. It can give:

- instrument settings: flux-line voltages, drive amplitude and frequency;
- physical overrides: flux in Phi0, ng.

`resolve(device, op)` gives the physical point of each element.

### 3.4 ModelSpec

A ModelSpec names the elements to model and gives the representation and
truncation of each:

- `Charge(ncut, nlevels)`: the exact charge basis |n| <= ncut, diagonalized
  and truncated to the lowest `nlevels` states; the exact charge operator.
- `Duffing(nlevels; ncut = 20)`: a Kerr oscillator matched to the exact
  charge model. f01, alpha and `|<0|n|1>|` are the exact ones; the levels are
  `f01 k + alpha k (k - 1) / 2` and the charge operator is
  `i |<0|n|1>| (b^dag - b)`. It differs from `Charge` only above the second
  level and in the matrix elements.
- `TwoLevel()` is `Duffing(2)`.
- `Fock(n)`: a resonator with photon numbers 0 to n - 1.

An element that is not in the spec is not modelled. A coupling is in the model
when both of its elements are. The tensor-product order is the sorted element
names.

It is an argument of a query. It is never stored in the device. The same
device and the same parameters can therefore be seen through different models,
and models can be compared with `discrepancy(twin, observable, specA, specB)`.

### 3.5 Observable

An Observable is a named predictor with a unit kind. Its definition is shared
with scqat (sec. 9).

Spectral observables are dressed: they are differences of eigenvalues of the
modelled system, so the spec decides what dresses them. Model `q1` alone for
the bare transmon; add `r1` to include its Lamb shift.

| observable | target | definition |
|---|---|---|
| `f01` | transmon q | E(q=1) - E(0) |
| `f12` | transmon q | E(q=2) - E(q=1) |
| `alpha` | transmon q | f12 - f01 |
| `f_r` | resonator r | E(r=1) - E(0) |
| `chi` | [q, r] | (f_r(q=0) - f_r(q=1)) / 2: half the shift, scqat's sign |
| `zz` | [a, b] | E(a=1, b=1) - E(a=1) - E(b=1) + E(0) |
| `g01` | [a, b] | g \|<0\|Q_a\|1>\| \|<0\|Q_b\|1>\| (local, not dressed) |
| `kappa` | resonator r | kappa_int + kappa_ext (not dressed) |
| `T1` | transmon q | the T1 parameter |

E(...) is a dressed energy. Every element not named is in its ground state, or
in the state given by `given` (for example `f_r` of r1 with q1 excited). A
dressed eigenstate is named by the bare product state it overlaps most, and
only when that overlap is at least `min_overlap` (default 0.6). Otherwise the
query throws `AmbiguousLabel`: the model is at or near an avoided crossing.

- Any threshold above 1/2 makes the naming one-to-one.
- The default 0.6 also refuses states that are nearly half and half. At exact
  resonance the two overlaps are 0.500007 and 0.499992, so which state gets
  the name would be an accident.

`chi` is positive when the resonator moves down with the qubit excited. The
full shift f_r(q=1) - f_r(q=0) is `-2 chi`. `T2star` and `T2echo` need a dephasing-noise model,
which is not part of v1.

### 3.6 Record

A Record is one measured value of one observable. It carries:

- the operating point it was measured at;
- sigma;
- the cooldown;
- the time;
- its source.

A record is immutable once it has been imported.

### 3.7 Twin

A Twin is a directory holding the design prior, the records, the versions and
HEAD (sec. 5).

---

## 4. Units

Files and memory use the same canonical units:

- cyclic GHz;
- ns;
- Phi0;
- V;
- dimensionless.

| kind | canonical | accepted in files |
|---|---|---|
| `freq` | GHz | GHz, MHz, kHz, Hz |
| `time` | ns | ns, us, ms, s |
| `flux` | Phi0 | Phi0 |
| `voltage` | V | V, mV |
| `flux_per_voltage` | Phi0/V | Phi0/V, Phi0/mV |
| `none` | 1 | (none) |

A plain number in a file is in the canonical unit. Any other unit is written
explicitly: `{ value = 215, unit = "MHz" }`. Angular units are not accepted in
files.

**The factor 2pi is applied only where an equation of motion is built:**
`Models.assemble` for every Hamiltonian, and the drive and flux terms that
`Floquet`, `Fields` and `Dynamics` add to it. In `assemble`,
frequencies enter H (rad/ns). Rates follow the same rule:

- T1 and Tphi are times. A collapse operator uses `Gamma = 1/T` in 1/ns, with
  no 2pi. A transmon gets `sqrt(1/T1) * lower` and `sqrt(2/Tphi) * N`, so its
  0-1 coherence decays at `1/(2 T1) + 1/Tphi`. Its `lower` is the ladder
  scaled by the charge matrix elements, with `<0|lower|1> = 1`.
- kappa is cyclic (GHz, the FWHM) and enters as `sqrt(2pi * kappa) * a`.

Collapse operators are built only with `assemble(...; dissipation = true)`,
which then requires T1 and Tphi of every modelled transmon and kappa_int and
kappa_ext of every modelled resonator.

Exported figures and tables show cyclic GHz.

---

## 5. Twin directory

```
<chip>/twin/
  design.toml                               the prior: design, EM, fab values
  scqo.toml                                 SCQO names -> twin names (sec. 9.2)
  records/<run>_<estimator>.toml            one file per imported estimator run
  versions/v0001.toml ...                   complete calibrated snapshots
  HEAD                                      one line: the current version id
```

The twin lives with the chip's topic in scq-reports
(`scq-reports/reports/<chip>/twin/`). SCQ.jl only takes a path. The test
fixtures live in `test/fixtures/`.

### 5.1 design.toml

```toml
[chip]
name = "5Q4C"

[elements.q1]
type        = "tunable_transmon"
Ec          = { value = 0.20, sigma = 0.01, source = "EM:sims/q1_cap.toml@a1b2c3d" }
Ej_max      = { value = 18.0, sigma = 1.5,  source = "Rn:W12" }
d           = { value = 0.30, sigma = 0.10 }
flux_offset = { value = 0.0,  sigma = 0.3 }     # Phi0, cooldown scope by default
ng          = { range = [0.0, 0.5] }            # uncontrolled: an interval
T1          = { value = 25, unit = "us" }

[elements.r1]
type      = "resonator"
f         = { value = 7.10, sigma = 0.02 }
kappa_ext = { value = 0.5, unit = "MHz" }

[couplings.q1_r1]
type    = "capacitive"
between = ["q1", "r1"]
g       = { value = 0.090, sigma = 0.010 }

[controls.q1_z]
type = "flux_line"
M    = { q1 = { value = 0.8, sigma = 0.2 }, q2 = 0.01 }   # Phi0/V, per element reached

[controls.q1_xy]
type         = "drive_line"
target       = "q1"
rabi_per_amp = { value = 0.05, sigma = 0.02 }             # GHz per unit amplitude
```

### 5.2 Records

```toml
[source]
estimator = "pair_coupler_spectroscopy_zz"
run       = "5Q4C_20261201-141100"
scqat     = "0.21.0"
file      = "pair_coupler_spectroscopy_zz_metadata.json"
cooldown  = "CD3"
time      = 2026-12-01T14:11:00

[[record]]
observable = "alpha"
target     = "c1"
at         = { c1_z = 0.012 }     # instrument setting as it was set (V)
value      = -0.2150              # GHz, converted from alpha_hz
sigma      = 0.0004               # GHz, from alpha_stderr_hz
```

An operating point is recorded as the instrument setting that was actually
used. The twin converts it through the control lines. The flux offsets and the
flux-line coefficients are therefore calibrated jointly from every record,
instead of by each estimator separately. An imported record file is never
overwritten.

### 5.3 Versions

A version is a complete snapshot, not a diff. It uses the same schema as
`design.toml`, plus a `[version]` table:

```toml
[version]
id       = "v0005"
parent   = "v0004"                 # "design" for the first calibration
created  = 2026-12-09T15:00:00
method   = "calibrate:wls"
prior    = "<sha256 of design.toml content>"
records  = ["20261201_..._zz.toml#<sha256>", ...]
spec     = "<ModelSpec, serialized>"
summary  = { chi2_red = 1.1, n_records = 12 }
```

The version hash is the SHA-256 of the canonical serialization of the
parameter content only: elements, couplings, controls, in sorted order. It does
not include the provenance. Two versions with identical parameters therefore
hash the same. `HEAD` names the version that studies use by default.

---

## 6. Schema (v1)

Parameters in **bold** are required for the element to be usable by a model.
A parameter that is missing is unknown, not zero. A computation declares the
parameters it needs, and `require` fails with the names of the missing ones.
Unknown keys are an error, which catches typos.

### Elements

| type | parameter | kind | default scope |
|---|---|---|---|
| `transmon` | **Ec**, **Ej** | freq | chip |
| | ng | none | cooldown |
| | T1, Tphi | time | cooldown |
| `tunable_transmon` | **Ec**, **Ej_max** | freq | chip |
| | **d** (junction asymmetry) | none | chip |
| | flux_offset | flux | cooldown |
| | ng | none | cooldown |
| | T1, Tphi | time | cooldown |
| `resonator` | **f** | freq | chip |
| | kappa_int | freq | cooldown |
| | kappa_ext | freq | chip |

### Couplings

| type | fields | parameter | kind | default scope |
|---|---|---|---|---|
| `capacitive` | `between = [A, B]` | **g** | freq | chip |

**Coupling convention.** `g` is the coefficient of the product of the two
elements' charge operators:

    H_c / h = g * Q_A * Q_B,
    Q = n - ng (Cooper-pair number) for a transmon,
    Q = i (a^dag - a) for a resonator.

The transmon-resonator case is the Hamiltonian of the old qr_coupling study,
`-i g (n - ng)(a - a^dag)`. The tests check that the two agree to 1e-9.

`g` does not depend on flux (chip scope). The exchange rate between the 0-1
transitions is a derived observable,

    g01 = g * |<0|Q_A|1>| * |<0|Q_B|1>|,

where `|<0|n|1>|` is approximately `(Ej/8Ec)^(1/4) / sqrt(2)` for a transmon,
and `|<0|Q|1>| = 1` for a resonator. This convention replaces both the old "g
at the idle frequencies" and the old 2Q1C study's
`g_const = g / sqrt(w1 w2)`.

### Controls

| type | fields | parameter | kind | default scope |
|---|---|---|---|---|
| `flux_line` | | `M = { <element> = ... }` | flux_per_voltage | cooldown |
| `drive_line` | `target` | rabi_per_amp | freq | cooldown |

The flux at an element is

    Phi_e = flux_offset_e + sum_l M[l][e] * V_l.

A flux line lists every element it reaches, which is how crosstalk is
expressed. An OpPoint may give `Phi_e` directly instead of voltages (design
mode). The Rabi rate on a drive line is `Omega/2pi = rabi_per_amp * amp`.

---

## 7. Modules

| module | owns |
|---|---|
| `Params` | `Param`, the belief types, unit kinds and the conversions at the file boundary |
| `Devices` | element, coupling and control types; the schema; parsing and validation; `require` |
| `Controls` | `OpPoint`, `resolve` (instrument -> physical) |
| `Records` | `Record`, the observable kinds, reading and writing record files |
| `Twins` | the twin directory: open, device(version), records, commit, hashes |
| `Models` | `ModelSpec`, `LocalModel`, `assemble(device, op, spec) -> System(H0, locals, c_ops, dims, drives)` |
| `Observables` | `Spectrum`, dressed labels, `predict` (sec. 3.5); f01(V) through the operating point |
| `Fields` | the classical field of a driven resonator, in closed form: constant drive, shaped pulses, a given photon number |
| `Floquet` | quasienergies and modes of a driven system, tracked against the drive amplitude |
| `Dynamics` | `Schedule` (gates, flux steps, modulation), `time_model`, `evolve`; see below |
| `Inference` | `calibrate(twin; free, spec, nuisance) -> Calibration` (the report), `run_plan`, `commit!(twin, cal)` -> new version |
| `Importers` | `read_run(twin, run_folder; sigma) -> RunImport` (the report), `import_records!(twin, imp)` -> record files (sec. 9) |
| `Store` | HDF5 results with units and provenance, `params_hash`, what a sweep may overwrite (sec. 11) |
| `Cases` | a study's task file: twin, version, model, operating point; strict keys |
| `studies/` | questions put to the twin; they parse no device files |

Dependency direction (one way):

    studies -> Inference, Dynamics -> Observables -> Models -> Controls -> Devices -> Params
    Observables -> Records (observable kinds)
    Twins -> Devices, Records -> Params

`using SCQ` exports every module.

**A moving flux** (`Dynamics`). H(t) is what `assemble` gives at the flux of that
instant, in the instantaneous eigenbasis of each element. The frequency, the
anharmonicity and the exchange rate therefore move together. Left out is the
term proportional to dPhi/dt that mixes the levels of one element, so the flux
must be slow against the element's own frequency. The evolution is in the lab
frame, without a rotating-wave approximation.

**A driven resonator** (`Fields`). On a resonator's drive line, `rabi` is the drive
rate eps of `da/dt = -2pi [(i delta + kappa/2) a + i eps]`.

---

## 8. Inference (v1)

`calibrate(twin; free, spec, nuisance, ...)` returns a `Calibration`, whose
printed form is the report. `commit!(twin, cal)` then writes it as a version.
Nothing is written before that.

**Cost.** Weighted least squares on `(predict - value) / sigma` over the
records, plus a prior term `(x - mean) / sigma` for each free parameter with a
Gaussian belief. Design values then regularize the directions the data do not
constrain. An `Interval` gives hard bounds and no prior term. A `Fixed` or
unknown parameter, once freed, has no prior.

**The prior is the design, not the current version.** A version was already
fitted to the records, so using it as the prior would count them twice.
`prior = "v0003"` is accepted only when none of the records went into that
version or its ancestors. Parameters that are not free are held at their value
in the current version.

**Scopes.** A `:chip` parameter is one number for all records. A `:cooldown`
parameter has one value per cooldown; `cooldown` says which one goes into the
version.

**Output:**

- the estimates and their covariance, from the Jacobian at the optimum
  (Laplace approximation). The version file stores the full covariance in
  `summary`, because Ec and Ej are strongly correlated;
- the reduced chi^2 (prior terms count as data) and the residual of each
  record. The quoted uncertainties trust the model: well above 1, they are too
  small;
- an identifiability report: the singular values of the records' Jacobian with
  each parameter in units of its prior width. Below 1, the records say less
  than the prior about that direction;
- `undetermined`: parameters that neither records nor prior constrain. Their
  sigma is infinite and `commit!` refuses them;
- other solutions within a chi^2 of 9. The flux offset and its mirror image,
  for example, can fit equally well;
- how many starting points reached the solution. When only one did, a better
  solution may have been missed;
- what is left out: held parameters whose uncertainty is not propagated.

**Minimizer.** Levenberg-Marquardt with bounds, from `nstart` starting points
(default 8) spread over the priors by a fixed sequence, so a calibration is
reproducible. Several starts are needed because f01 is periodic in flux. A point
where the model has no answer (a dressed state without a name, Ej = 0) is
replaced by the next one of the sequence.

With several elements there is a second reason. At a crossing of two elements
the dressed states lose their names, so a fit that starts with the coupler above
the qubit cannot reach a solution with the coupler below it. The starts are
therefore sorted by the order of the elements' frequencies at the operating
points, and each of the (at most 4) most likely orders gets `nstart` of them.
They run in rounds that drop the worse half, on Julia's threads (`julia -t 4`).

Three details matter once f01 is known to kHz (found on the first real data,
CrossV1 q4, where the plain method converged from none of 8 starts):

- Ec and Ej_max nearly compensate, so chi^2 is a narrow bent valley. Each step
  carries a second-order correction (geodesic acceleration) that follows it.
- A parameter that reaches its bound is fixed there and the others are solved
  again, instead of cutting the whole step off.
- The model depends on the SQUID asymmetry only through d^2. The fitter works
  in d^2; a fit near d = 0 has no slope in d to follow.

A d without a prior that ends at 0, where the model is flat in it, is reported
as undetermined. Give it a prior (`{ value = 0.0, sigma = 0.3 }`), scan it, or
fix it in the design, before committing.

The Laplace approximation does not hold for d next to 0: the slope in d is zero
there, so d looks independent of M, while a larger d in truth comes with a
larger M. Within 10 sigma of 0 the other parameters therefore follow d^2 along
the valley and the posterior of d is integrated numerically. On 2X2Q this took
the sigma of M from 0.001 to 0.045 Phi0/V; refits at fixed d give 0.041.

**Nuisance parameters** (Interval belief) are handled in one of two declared
ways:

- `Profile(n)`: the parameter is constant but unknown. Fit at each grid value,
  weight each fit by its likelihood `exp(-chi2 / 2)`, and add the scatter of
  the estimates to the covariance. Values the records rule out drop out.
- `Marginalize(n)`: the parameter moves during a measurement. Average every
  prediction over the interval, then fit once.

**Exact models only.** The first calibration uses the exact charge-basis
transmon. For the qq_coupling example (Ej/Ec = 76), `transmon_approx` is off
by +8.7 MHz in f01 and +21.5 MHz in alpha. Inverting f01 = 4.912 GHz,
alpha = -0.215 GHz exactly gives Ec = 0.1947, Ej = 16.80, not the naive
Ec = 0.215, Ej = 15.28.

**Staged plans** are a TOML list of `[[stage]]` tables (`read_plan`,
`run_plan`). Each stage names its free parameters, its record filter and its
spec. A parameter freed again takes the earlier stage's estimate as its prior,
and the two stages may then not share records. `commit!` writes the whole plan
as one version.

**Parameters that dress each other belong in one stage.** A coupling fitted
after the qubit moves the qubit. On 2X2Q, q1 alone, then r1, then chi -> g left
the f01 of q1 2.3 MHz (114 sigma) and the f_r of r1 1.9 MHz off in the q1 + r1
model. `shifted_records` predicts every record again with the finished plan, in
the models of its own and of later stages that hold the same elements or more,
and `commit!` refuses the plan when a pull moved by more than 3. (Versions that
are committed one after another are not checked against each other.) The record
filter `elements = ["q1", "r1"]` takes every record that uses no other element.

**A parameter that serves one stage only** goes into the stage's `locals`. A pair
with its coupler is fitted without the resonators (four or five elements are too
many levels), so the `Ej_max` of its qubits also takes up the resonators' shift:
right in that model, wrong in the device. A local parameter has its design prior,
is judged only in its own stage's model, and is not written into the version.

**Using a version.** `anchor(device, op, spec, f01)` moves `Ej_max` (or
`flux_offset`) until the dressed f01 of each element is the one measured now. It
undoes drift, and it is the counterpart of `locals` when a pair is modelled
without its resonators. The result is a device for one question, never a version.
`sample_devices(tw, version, n)` draws devices from the covariances stored with
the version and its ancestors; the spread of an answer over them is its
uncertainty. Parameters that were held in the fits are held here too.

**The uncertainty of a frequency** is not the scatter of its value over
`sample_devices`. An f01 known to kHz with an Ec known to MHz leaves Ec and Ej in a
narrow bent valley. Draws from the covariance leave it: for CrossV1 q4 their f01
scatters by 28 MHz where the version knows it to 0.1 MHz. Use `linear_spread`, or
`anchor` each draw as `cz_gate` does.

**Does a version still describe the chip?** `compare_records(tw, version)` predicts
every record in the model of the fit it belongs to (with that fit's `locals`) and
says `fits`, `off`, `unsure` (within the version's own uncertainty), `unfitted` (no
fit holds these elements) or `none`. Versions list the record files of each fit since
2026-12-29; for older ones the fit is found from the elements a file measured.
A typical order:

1. each transmon with its resonator: f01(V), alpha, f_r, chi;
2. rates: kappa, T1;
3. each pair with its coupler: ZZ and f01 against the coupler, with the qubits'
   Ej_max as `locals`.

**Later:**

- Expensive forward models (for example MIST thresholds against experiment)
  run as an outer loop. Each iteration is a version, chained to the previous
  one by `parent`, and caches key on (twin hash, spec hash).
- Full Bayesian inference (MCMC), behind the same interface.

---

## 9. scqat contract

### 9.1 What is read

The unit of import is one SCQO **run folder**. An scqat `*_metadata.json` alone
does not say which element it is about, in which cooldown, or at which bias:

| file of the run | what is taken from it |
|---|---|
| `record.json` | run id, experiment, cooldown, outcome per target, scqat version |
| `parameters.json` | the swept flux line, the analysis options |
| `device_before.json` | the idle bias of every flux line |
| `result.json` | the run's own f01 (Ramsey) and its sweet spot (axis check) |
| `analysis/<target>/*_metadata.json` | the values and their sigmas |
| `analysis/<target>/*_plotdata.nc` | the points of a flux sweep (netCDF4 is HDF5) |

```julia
imp = read_run(tw, "<run folder>"; sigma = Dict("chi" => 5e-5))   # writes nothing
imp                                                               # records, and what was skipped and why
import_records!(tw, imp)                                          # writes records/*.toml
```

### 9.2 Names

`scqo.toml` in the twin directory translates the names. Every flux line of the
twin must be listed, because a bias left out of a record is read as 0 V
(sec. 3.3). A flux line takes a list of names, since SCQO has renamed them over
time.

```toml
device = "5Q4C"
[elements]
q1 = "q1"
[resonators]
q1 = "r1"
[couplers]
q1_q2 = "c12"
[flux_lines]
q1_z  = ["z1", "q1_z", "q1"]
c12_z = ["zc12", "q1_q2_c_z", "q1_q2_c", "q1_q2"]
```

A sweep that names no line is one of the target's own line, looked up by the
name of the target. So the list holds the qubit's name (`q1`), and the pair's
(`q1_q2`) for the line of its coupler.

### 9.3 The table

`Importers.IMPORTERS`, one entry per estimator. It is the only contract with
scqat, and it uses the observable definitions of sec. 3.5.

| estimator | records | sigma |
|---|---|---|
| `qubit_relaxation` | T1 | stderr |
| `qubit_echo` | T2echo | stderr |
| `qubit_spectroscopy` | f01 | stderr of the peak |
| `ramsey` | f01 | assigned |
| `qubit_spectroscopy_ladder` | f12; the centre of a charge-parity doublet | stderr of the peak |
| `qubit_flux_arch` | f01(V), the points the arch fit kept | scatter about that fit, `sqrt(redchi)` |
| `qubit_ramsey_flux_pulse` | f01(V) | stderr per point |
| `resonator_spectroscopy` | f_r, kappa | stderr |
| `resonator_spectroscopy_flux` | f_r(V) | assigned |
| `readout_freq_fidelity` | chi, f_r, kappa | assigned |
| `pair_coupler_spectroscopy_zz` | f01 and alpha of the coupler | stderr |
| `zz_ramsey` | zz(V of the coupler), without the points whose fringe may have folded | stderr per point |

`qubit_spectroscopy_ladder` was written from scqat's source: no stored run of
it was at hand. The others were checked on real 5Q4C runs, except the absolute
axis of `qubit_spectroscopy_flux` with couplers (those early runs do not record
the coupler bias, so they are refused) and the coupler's alpha (no stored run
has one).

### 9.4 Rules

- **Nothing is guessed.** A value that cannot be placed is skipped and listed
  with the reason: a failed fit, no sigma, an unclear axis, an unknown name.
- **"Assigned" sigma.** scqat gives no uncertainty for these. The caller
  assigns one, and the record file says so (`assigned_sigma`). An assigned
  sigma never replaces one that scqat gives.
- **The flux axis.** It is the line's voltage in `*_flux` experiments and a
  pulse on top of the idle bias in `*_flux_pulse`. When the run reports its own
  sweet spot, the import checks the axis against it and refuses on a
  contradiction.
- **Voltages are taken as the run states them** (user, 2026-12-28: "whatever it is
  given, it computes with"). The import corrects no instrument. One case is
  known: a flux pulse of the Qblox drivers left the module at 1/sqrt(2) of the volts
  stated until the correction released in SCQO 7.5.0, while the standing bias was
  right. Such a run has to be converted before it is used, or `M` means two things.
- **Several targets that each sweep their own line** sweep them over the same
  values: at the same time on QM (user, 2026-12-12; the programs align all
  targets), one after another on Qblox (both drivers), where the other lines stand
  at idle meanwhile. `SWEEPS_TOGETHER` says which, by the run's `backend`; every line
  that moved enters the operating point. A backend that is not listed is refused.
- **A fringe that may have folded is left out.** A Ramsey frequency is a
  magnitude and is sampled: past 0 or the Nyquist limit it comes back as its
  mirror image, and a ZZ taken from it changes sign. The import walks the sweep
  from the idle bias outwards and stops where a value is within one resolution
  of a limit, or where its mirror image continues the sweep better.
- **Quick-look model parameters are not imported.** These are the parameters
  scqat fits with approximate models, for example `qubit_flux_arch`'s
  `ec_ghz`, `ej_sum_ghz` and `asymmetry_d`. The f01(V) points are imported
  instead.
- scqat is read-only on this machine. Nothing here requires changing it.

### 9.5 Later

- **Simulated measurement**: SCQ.jl writes a netCDF dataset that an
  scqat parser reads. The same estimator then runs on simulation and on
  experiment. This catches mismatches between definitions and biases in the
  fits.

---

## 10. scq_design contract

Design numbers enter through `design.toml` only. Each entry carries
`source = "EM:<path>@<commit>"`, the same practice scq-reports uses for numbers
it copies.

A circuit level (capacitance matrix, junctions) that derives Ec, Ej and g
priors is a later layer. v1 stops at Hamiltonian parameters.

---

## 11. Results and provenance

Every study result (HDF5) carries these attributes:

- the twin path, the version id and the twin hash;
- the model spec and its hash;
- the unit of each dataset.

A study that sweeps a device parameter stores the swept axis; the twin hash is
that of the version it started from.

A file that is expensive to compute also carries a `params_hash` of everything it
depends on, and `plan_writes` decides before a sweep what to reuse. MIST keeps
two such hashes, so that a new pulse does not invalidate its Floquet basis.

---

## 12. Build order

1. `Params`, `Devices`, `Controls`, `Records`, `Twins`, plus `test/`.
2. `Models.assemble` and `Observables` for transmon, tunable transmon,
   resonator and capacitive coupling. The old code serves only as a numerical
   reference.
3. `Inference`:
   - first a single transmon, generalizing `fit_transmon_params` from
     duffing_to_transmon: f01(V) and alpha jointly, exact charge model;
   - then staged calibration of coupled elements.
4. scqat importer tables.
5. (done) Port the studies:
   - transfer: both graph builders are replaced by `assemble`;
   - then qq/qr coupling, parametric, floquet_hybridization and MIST.

   Then build the generic `Store`, delete `SimulationConfig.jl` and the old
   components, and rewrite `CLAUDE.md`, `CONVENTIONS.md` and
   `docs/getting-started.md`.
6. Later:
   - uncertainty propagation by sampling;
   - validation by simulated measurement;
   - experiment design (which measurement narrows the posterior most);
   - the circuit layer.

---

## 13. Decisions

2026-12-09 (user):

- twin data is kept per chip, in scq-reports;
- v1 inference is weighted least squares plus covariance plus an
  identifiability report;
- the v1 parameter level is Hamiltonian;
- T1 is a twin parameter (time, cooldown scope);
- drive belongs to the operating point and the drive line;
- there is one coupling parameter `g`, and g01 is derived;
- representation belongs to `ModelSpec`;
- Julia and Python are split by role (sec. 2).

2026-12-09 (user, confirmed):

- the coupling convention of sec. 6: `g` is the coefficient of `Q_A Q_B`;
- a flux line that an operating point does not name is at 0 V;
- the twin lives at `scq-reports/reports/<chip>/twin/`.

2026-12-09 (step 2):

- a dressed state is named only when its overlap is at least 0.6 (sec. 3.5).

2026-12-12 (step 3, sec. 8):

- the prior of a calibration is the design, never a version fitted to the same
  records;
- `Profile` weights its points by likelihood. Equal weights were tried first
  and averaged in values of ng that the records rule out.

2026-12-12 (step 4):

- `chi` follows scqat: half the shift, (f_r(0) - f_r(1)) / 2 (user);
- the unit of import is a run folder, and nothing without a sigma is imported
  (sec. 9).
- several targets that sweep their own flux lines in one run sweep them at the
  same time (user, sec. 9.4).

2026-12-28 (after the first use on hardware, 2X2Q; branch `feature/cz-study`):

- the twin's use so far is where a two-qubit gate sits and whether a suspected
  cause can explain a measurement. The scripts written that morning became the
  study `cz_gate`, `locals`, `anchor` and `sample_devices` (sec. 8);
- a prediction is a parameter for the next run, never a value for SCQO's stores:
  those take measured values only;
- the 1.4 between a volt of standing bias and a volt of pulse on 2X2Q was
  sqrt(2), from the instrument. qblox-scheduler leaves the modulation of a
  flux sequencer on, and Qblox documents a factor 1/sqrt(2) on the output in that
  mode ("Baseband sequencer modes"); the standing bias comes from the module's
  offset DAC, without it. Measured with the bias moved by 8 mV and the apex found
  with a pulse: 1.42 with the modulation on, 1.004 with it off. The drivers were
  corrected the same day (1.007). The import converts nothing (sec. 9.4). With the
  pulses of the older runs multiplied by 1/sqrt(2) beforehand, the f01 of q3 at five
  standing biases is predicted within 4.1 MHz from an arch taken with pulses; with
  the volts as stated it was 17 to 42 MHz off.

2026-12-28 (first test on a whole chip, 2X2Q, on Qblox; branch
`fix/twin-calibration`):

- parameters that dress each other are fitted in one stage, and `commit!`
  refuses a plan that spoiled its own earlier stages (sec. 8);
- starting points cover the orders of the elements' frequencies (sec. 8);
- next to d = 0 the covariance is integrated, not linearized (sec. 8);
- whether several targets sweep together depends on the backend (sec. 9.4);
- on 2X2Q a volt of standing bias moved the flux 1.42 to 1.46 times as much as a
  volt of pulse (the instrument, see above).

2026-12-13 (step 5):

- the four transfer and parametric studies are one, `transfer`: they differed
  only in their schedule. `duffing_to_transmon` became `transmon_from`;
- a study's case has one file, `task.toml`, which names a twin and a version;
- frequencies are stepped by flux, not by setting omega. `flux_for` finds the
  flux for a wanted f01, and refuses one the qubit cannot reach;
- the MIST field uses the f_r and chi the twin predicts, unless the task gives
  measured ones. On paper_q1 the twin predicts chi = 65 kHz, the paper uses 74.
