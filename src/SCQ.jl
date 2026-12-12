"""
    SCQ

Superconducting Circuit Quantum simulation toolkit. Bundles the component
parameter structs and the simulation modules into one package so notebooks
can `using SCQ` regardless of where they live in the tree (no `../module`
relative includes).

Submodules are included in dependency order and re-exported, so all public
names are available directly after `using SCQ`. They also remain reachable
under their own namespace, e.g. `SCQ.Transmon`, `SCQ.SimulationConfig`.
"""
module SCQ

using Reexport

# --- bare components (atomic; no sibling deps) ---
include("components/bare/Transmon.jl");              @reexport using .Transmon
include("components/bare/Resonator.jl");             @reexport using .Resonator
include("components/bare/Qubit.jl");                 @reexport using .Qubit
include("components/bare/Driving.jl");               @reexport using .Driving
include("components/bare/DuffingOscillator.jl");     @reexport using .DuffingOscillator

# --- composite components (built from bare) ---
include("components/composite/TransmonResonator.jl");  @reexport using .TransmonResonator
include("components/composite/ResonatorWaveguide.jl"); @reexport using .ResonatorWaveguide
include("components/composite/ExchangeCoupling.jl");    @reexport using .ExchangeCoupling

# --- config loader (zero physics deps) ---
include("SimulationConfig.jl");                     @reexport using .SimulationConfig

# --- digital twin core (docs/design/digital_twin.md). Submodules, NOT re-exported
#     at the top level until the old components and loaders are removed: use
#     `using SCQ.Twins` etc. Dependency order: Params -> Devices -> Controls ->
#     Records -> Twins; Controls -> Models -> Observables -> Inference;
#     Twins -> Importers. ---
include("twin/Params.jl")
include("twin/Devices.jl")
include("twin/Controls.jl")
include("twin/Records.jl")
include("twin/Twins.jl")
include("twin/Models.jl")
include("twin/Observables.jl")
include("twin/Inference.jl")
include("twin/Importers.jl")

# --- simulations ---
include("simulations/Floquet.jl");                  @reexport using .Floquet
include("simulations/ParametricDrive.jl");          @reexport using .ParametricDrive
include("simulations/QR_coupling/Semiclassical.jl"); @reexport using .MISTSemiclassical
include("simulations/QR_coupling/MISTStorage.jl");   @reexport using .MISTStorage

# NOTE: the MIST orchestration workflow (run_mist_task etc.) lives in the study
# folder (studies/mist/workflow.jl), not here. Per CONVENTIONS.md,
# study workflows are promoted into src/ only once mature and reused by 2+
# studies. The package provides the primitives it is built on (above).

end # module SCQ
