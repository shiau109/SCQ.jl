"""
    SCQ

Simulation of superconducting circuits around a digital twin of the chip. One
description of the device (a design, or a version calibrated on measurements)
answers every question; see docs/design/digital_twin.md.

    Params -> Devices -> Controls -> Records -> Twins -> Importers
                            |
                            +-> Models -> Observables -> Inference
                                             |
                                             +-> Dynamics
    Fields, Floquet                 solvers that take numbers and matrices
    Store, Cases                    results on disk; the task file of a study
    Readout                         a readout resonator, its filter and its pulses, as a task gives them

Frequencies are cyclic GHz and times ns everywhere outside the Hamiltonians.
"""
module SCQ

using Reexport

include("Params.jl");      @reexport using .Params
include("Devices.jl");     @reexport using .Devices
include("Controls.jl");    @reexport using .Controls
include("Records.jl");     @reexport using .Records
include("Twins.jl");       @reexport using .Twins
include("Models.jl");      @reexport using .Models
include("Observables.jl"); @reexport using .Observables
include("Inference.jl");   @reexport using .Inference
include("Importers.jl");   @reexport using .Importers
include("Fields.jl");      @reexport using .Fields
include("Floquet.jl");     @reexport using .Floquet
include("Dynamics.jl");    @reexport using .Dynamics
include("Store.jl");       @reexport using .Store
include("Cases.jl");       @reexport using .Cases
include("Readout.jl")      # names as short as `Shape` stay behind `using SCQ.Readout: ...`

end # module SCQ
