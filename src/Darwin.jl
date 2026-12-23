"""
A Julia implementation of the Darwin3 ecosystem model built with Agate.jl.
"""
module Darwin

import Agate
using Agate.Components: Plankton, Pool
using Agate.Library.Allometry: AllometricParam, PowerLaw
using Agate.ModelFamilies: AbstractModelFamily
using Agate.Parameters: DiameterIndexedVectorDefault, Parameter
using Agate.Processes:
    CappedSum,
    CoupledProduct,
    ExternalSource,
    Geider,
    Growth,
    Liebig,
    Light,
    LinearInhibition,
    LinearMortality,
    LinearRemineralization,
    LinearSaturation,
    Monod,
    Mortality,
    NutrientLimitation,
    NutrientResponse,
    Photoacclimation,
    Products,
    Q10,
    QuadraticMortality,
    Remineralization,
    Temperature,
    ThresholdMortality,
    Wroblewski1977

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
Temperature-dependent linear and quadratic mortality act on the biomass
above each class's minimum.
Mortality supplies dissolved and particulate organic matter and particulate silica.
Particulate organic matter dissolves into organic pools that remineralize to
DIC, ammonium, phosphate and dissolved iron. Particulate silica dissolves to
silicate. These background rates depend on temperature.
Local light inhibits both stages of nitrification, ammonium oxidation to
nitrite and nitrite oxidation to nitrate.
A fraction of dissolved phosphorus produced by mortality and particulate
turnover enters coloured dissolved organic matter (CDOM, mmol P m⁻³).
Degradation and light-driven bleaching return its C, N, P and Fe to the
dissolved organic pools. This reduction omits grazing and calcification.
Mortality export fractions vary linearly with log volume. For diameters outside
the reference range, check both export fractions and override them if needed.
The 16 Zoo quadratic rates are positional. Supply `zoo_quadratic_mortality_rate`
when changing the Zoo size grid.
Supply `temperature` (°C) and local `PAR` (µmol photons m⁻² s⁻¹) as Agate
auxiliary fields.
Keywords are forwarded to `Agate.Construction.construct`.
"""
function construct(variant::Symbol=:Follett2022; kwargs...)
    return Agate.Construction.construct(Follett2022(), variant; kwargs...)
end

include("Follett2022/components.jl")
include("Follett2022/processes.jl")
include("Follett2022/parameters.jl")

end
