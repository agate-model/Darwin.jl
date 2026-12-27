"""
A Julia implementation of the Darwin3 ecosystem model built with Agate.jl.
"""
module Darwin

import Agate
using Agate.Components: Plankton, Pool, component_diameters, component_state_tracers
using Agate.Library.Allometry:
    AllometricParam,
    PowerLaw,
    allometric_palatability_log_gaussian,
    allometric_scaling_power
using Agate.ModelFamilies: AbstractModelFamily, component_definitions, default_plankton_pfts
using Agate.Parameters: ConstructionParameter, DerivedDefault, InteractionMatrix, Parameter
using Agate.Processes:
    CappedSum,
    Consumption,
    CoupledProduct,
    ExternalSource,
    FluxCoupling,
    Geider,
    Growth,
    GrowthRateLimit,
    Liebig,
    Light,
    Linear,
    LinearInhibition,
    LinearSaturation,
    Loss,
    Monod,
    Mortality,
    NutrientLimitation,
    NutrientResponse,
    ParticleScavenging,
    Photoacclimation,
    PreferentialGrazing,
    Products,
    Q10,
    Quadratic,
    Remineralization,
    Temperature,
    Threshold,
    Wroblewski1977
using Oceananigans.Grids: Flat, topology

struct Follett2022 <: AbstractModelFamily end

Agate.Construction.family_id(::Follett2022) = :Darwin

function Agate.ModelFamilies.select_variant(family::Follett2022, ::Val{:Follett2022})
    return family
end

"""
    Darwin.construct(variant::Symbol=:Follett2022; kwargs...)

Construct the Darwin model through Agate. The default `:Follett2022` variant targets
the explicit-bacteria experiment of [Follett et al. (2022)](https://doi.org/10.1073/pnas.2110993118).
All 31 phototrophs grow with prognostic chlorophyll. Diazo and Tricho meet their
nitrogen demand by fixation. The other phototrophs use ammonium, nitrite and
nitrate. Diatom also requires silicate.
Dino and Zoo graze according to the total palatable biomass available to
each consumer. The Zoo component contains 15 size-selective `Zoo` classes
and one `ZooGeneralist` class. Specialists use a log-Gaussian preference.
Generalists give equal preference to all prey at most one fifth of their
diameter. Override `palatability` with a consumer-by-prey
matrix to change the food web. Zero links are omitted during construction.
Reconstruct the model to activate a previously omitted link.
Temperature-dependent linear and quadratic mortality act on the biomass
above each class's minimum.
Mortality supplies dissolved and particulate organic matter and particulate silica.
Particulate organic matter dissolves into organic pools that remineralize to
DIC, ammonium, phosphate and dissolved iron. Particulate silica dissolves to
silicate. These background rates depend on temperature.
Ligand binding determines the free fraction of dissolved iron (`FeT`).
Particle scavenging removes free iron at a rate that depends on `POC`.
Set `iron_scavenging_rate` to zero to disable scavenging.
Darwin and the matched DarOne runs omit the archived experiment's free iron
cap (`DARWIN_MINFE`), so more dissolved iron can remain after large inputs.
Bact growth requires DOC, DON, DOP and DOFe. Initialise the `O2` tracer
(mmol O₂ m⁻³) to set an independent limit on bacterial production.
Phototrophs release 170 moles of oxygen per mole of phosphate taken up.
Above `critical_oxygen` (6 mmol O₂ m⁻³), background DOP remineralization
consumes 170 moles of oxygen per mole of phosphorus. Bacterial growth consumes
`oxygen_per_bacterial_carbon` (467/106) moles of oxygen per mole of carbon
retained. Its reciprocal sets the default bacterial oxygen yield.
At and below the threshold both oxygen sinks stop. Oxygen still limits
bacterial growth. Bacteria retain 14% of uptake by default and return the
remainder as DIC, ammonium, phosphate and dissolved iron.

Follett2022 includes parameterized denitrification. Below `critical_oxygen`,
remineralization and bacterial respiration stop releasing ammonium and consume
104 moles of nitrate per mole of phosphate released, increasing alkalinity.
If nitrate is also below `critical_nitrate` (0.01 mmol N m⁻³), background
organic turnover, opal dissolution and dark CDOM degradation stop.
Bacterial respiration can still draw nitrate below zero, as in Darwin3.

Local light inhibits both stages of nitrification, ammonium oxidation to
nitrite and nitrite oxidation to nitrate. Nitrate uptake adds one equivalent
of alkalinity (`ALK`, mmol eq m⁻³) per mole and nitrate production removes one.
Cocco forms 0.8 moles of attached calcite per mole of organic carbon produced.
Set `cocco_calcite_to_organic_carbon` to zero to disable calcification.
Each mole of calcite formed consumes one mole of DIC and two equivalents of
alkalinity. Grazing and mortality release the calcite attached to lost Cocco
biomass into free calcite (`PIC`). Dissolution of `PIC` restores DIC and
alkalinity independently of temperature.
A fraction of dissolved phosphorus produced by grazing, mortality and particulate
turnover enters coloured dissolved organic matter (CDOM, mmol P m⁻³).
Degradation and light-driven bleaching return its C, N, P and Fe to the
dissolved organic pools.
Mortality export fractions vary linearly with log volume. For diameters outside
the reference range, check both export fractions and override them if needed.
Changing `plankton_pfts=(Zoo=(Zoo=sizes,),)` retains the generalist.
Use `plankton_pfts=(Zoo=(Zoo=sizes, ZooGeneralist=0),)` to omit it.
Supply `zoo_quadratic_mortality_rate` when changing the Zoo grid. Its default
rates are positional, with specialists first and generalists last.
Supply `temperature` (°C) and local `PAR` (µmol photons m⁻² s⁻¹) as Agate
auxiliary fields.

On a grid with a vertical dimension, phototroph carbon and chlorophyll sink
together. Bacteria also sink according to size. Zoo remains suspended.
POC, PON, POP, POFe and POSi sink at 10 m day⁻¹. Free PIC sinks at 15 m day⁻¹.
Boxes omit sinking by default.
Pass `sinking_tracers=nothing` to disable sinking or a named tuple of tracer
speeds in m s⁻¹ to replace the full set. Set `open_bottom=false` to taper
the velocities to zero at the seafloor. Other keywords are forwarded to
`Agate.Construction.construct`.
"""
function construct(
    variant::Symbol=:Follett2022;
    grid=nothing,
    plankton_pfts=(;),
    scalar_type=nothing,
    sinking_tracers=sinking_speeds(grid, plankton_pfts, scalar_type),
    kwargs...,
)
    return Agate.Construction.construct(
        Follett2022(), variant; grid, plankton_pfts, scalar_type, sinking_tracers, kwargs...
    )
end

include("Follett2022/components.jl")
include("Follett2022/processes.jl")
include("Follett2022/parameters.jl")
include("Follett2022/sinking.jl")

end
