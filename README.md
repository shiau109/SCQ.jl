# SCQ.jl

Simulation of superconducting circuits around a digital twin of the chip.

A device is described once, by its Hamiltonian parameters with their uncertainties. From that
description the package computes spectra, dispersive and ZZ shifts, time evolution under flux
pulses, Floquet modes, and measurement-induced transitions. It also works backwards: measured runs
are imported, and the parameters are calibrated on them and stored as a new version.

```julia
using SCQ

tw = open_twin("devices/two_transmon")
d  = device(tw)
predict(d, :zz, [:q1, :q2], OpPoint(q1 = (flux = 0.1,)), ModelSpec(q1 = Charge(15, 4), q2 = Charge(15, 4)))   # GHz
```

- [Getting started](docs/getting-started.md): install, ask a question, run a study, calibrate
- [Studies](studies/README.md): the simulations that are ready to run
- [Changes](CHANGELOG.md)
- [The design](docs/design/digital_twin.md): concepts, units, conventions, decisions
- [The web page](web/README.md): run the studies from a browser and look at earlier results
- [Conventions](CONVENTIONS.md): how a study and a case are organized

Needs Julia 1.12 or later. Set up once with `julia --project=. -e "using Pkg; Pkg.instantiate()"`.
