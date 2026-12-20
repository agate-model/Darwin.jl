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
    Geider,
    Growth,
    Liebig,
    LinearRemineralization,
    Monod,
    NutrientLimitation,
    NutrientResponse,
    Photoacclimation,
    Q10,
    Remineralization,
    Temperature,
    Wroblewski1977

struct FixedStoichiometry <: AbstractModelFamily end

Agate.Construction.family_id(::FixedStoichiometry) = :Darwin

function Agate.ModelFamilies.select_variant(
    family::FixedStoichiometry, ::Val{:FixedStoichiometry}
)
    return family
end

"""
    Darwin.construct(variant::Symbol=:FixedStoichiometry; kwargs...)

Construct the Darwin model through Agate. The default `:FixedStoichiometry` variant
includes particulate silica dissolution at its 20 °C rate and PicoEuk growth
with prognostic chlorophyll. PicoEuk use ammonium, nitrite and nitrate.
Other plankton remain inactive.
Supply `temperature` (°C) and local `PAR` (µmol photons m⁻² s⁻¹) as Agate
auxiliary fields.
Keywords are forwarded to `Agate.Construction.construct`.
"""
function construct(variant::Symbol=:FixedStoichiometry; kwargs...)
    return Agate.Construction.construct(FixedStoichiometry(), variant; kwargs...)
end

function Agate.ModelFamilies.component_definitions(::FixedStoichiometry)
    carbon_and_chlorophyll_states = (;
        states=(carbon=:carbon, chlorophyll=nothing), reference_state=:carbon
    )
    carbon_only_states = (; states=(carbon=:carbon,), reference_state=:carbon)

    base_composition = (
        nitrogen=:nitrogen_to_carbon, phosphorus=:phosphorus_to_carbon, iron=:iron_to_carbon
    )
    diazotroph_composition = (; base_composition..., iron=:diazotroph_iron_to_carbon)
    diatom_composition = (; base_composition..., silicon=:silicon_to_carbon)

    # Equivalent spherical diameters in µm, converted once from the DarOne
    # v0.2.1 data.darwin volume grid. Keep enough digits to recover BIOVOL.
    return (
        Pro=Plankton(;
            carbon_and_chlorophyll_states...,
            composition=base_composition,
            size_structure=[0.62182349282638],
        ),
        Syn=Plankton(;
            carbon_and_chlorophyll_states...,
            composition=base_composition,
            size_structure=[0.92186457388374],
        ),
        PicoEuk=Plankton(;
            carbon_and_chlorophyll_states...,
            composition=base_composition,
            size_structure=(
                n=2, min_esd=1.366680902838, max_esd=2.0261291550809, spacing=:log
            ),
        ),
        Cocco=Plankton(;
            carbon_and_chlorophyll_states...,
            composition=base_composition,
            size_structure=(
                n=5, min_esd=3.003773115249, max_esd=14.509990426515, spacing=:log
            ),
        ),
        Diazo=Plankton(;
            carbon_and_chlorophyll_states...,
            composition=diazotroph_composition,
            size_structure=(
                n=4, min_esd=3.003773115249, max_esd=9.7873952243126, spacing=:log
            ),
        ),
        Tricho=Plankton(;
            carbon_and_chlorophyll_states...,
            composition=diazotroph_composition,
            size_structure=[14.509990426515],
        ),
        Diatom=Plankton(;
            carbon_and_chlorophyll_states...,
            composition=diatom_composition,
            size_structure=(
                n=9, min_esd=3.003773115249, max_esd=70.091785930407, spacing=:log
            ),
        ),
        Dino=Plankton(;
            carbon_and_chlorophyll_states...,
            composition=base_composition,
            size_structure=(
                n=8, min_esd=6.6018723969556, max_esd=103.91234026201, spacing=:log
            ),
        ),
        Zoo=Plankton(;
            carbon_only_states...,
            composition=base_composition,
            size_structure=(
                n=16, min_esd=4.4531479670318, max_esd=1635.5624297898, spacing=:log
            ),
        ),
        Bact=Plankton(;
            carbon_only_states...,
            composition=base_composition,
            size_structure=(
                n=3, min_esd=0.41943737419241, max_esd=0.92186457388374, spacing=:log
            ),
        ),
        DIC=Pool(:carbon),
        NH4=Pool(:nitrogen),
        NO2=Pool(:nitrogen),
        NO3=Pool(:nitrogen),
        PO4=Pool(:phosphorus),
        FeT=Pool(:iron),
        POSi=Pool(:silicon),
        SiO2=Pool(:silicon),
    )
end

function Agate.ModelFamilies.process_definitions(::FixedStoichiometry)
    # DarOne combNO = 1 shares one saturation denominator between nitrite and nitrate.
    nitrogen = NutrientLimitation(
        CappedSum();
        responses=(
            ammonium=NutrientResponse(
                Monod();
                resource=:NH4,
                bindings=(half_saturation=:ammonium_half_saturation,),
            ),
            oxidised=NutrientResponse(
                Wroblewski1977();
                resources=(:NO2, :NO3),
                inhibitor=:NH4,
                bindings=(
                    half_saturation=:nitrate_half_saturation,
                    inhibition=:ammonium_inhibition,
                ),
            ),
        ),
    )
    nutrients = NutrientLimitation(
        Liebig();
        responses=(;
            nitrogen,
            phosphorus=NutrientResponse(
                Monod();
                resource=:PO4,
                bindings=(half_saturation=:phosphate_half_saturation,),
            ),
            iron=NutrientResponse(
                Monod(); resource=:FeT, bindings=(half_saturation=:iron_half_saturation,)
            ),
        ),
    )
    return (
        picoeuk_growth=Growth(
            Photoacclimation(Geider(); driver=:PAR);
            plankton=:PicoEuk,
            reference_resource=:DIC,
            additional_resources=(nitrogen=(:NH4, :NO2, :NO3), phosphorus=:PO4, iron=:FeT),
            factors=(; nutrients, temperature=Temperature(Q10(:plankton))),
            bindings=(
                maximum_rate=:maximum_photosynthetic_rate, alpha=:chlorophyll_specific_slope
            ),
        ),
        silica_dissolution=Remineralization(
            LinearRemineralization();
            sources=:POSi,
            destination=:SiO2,
            bindings=(rate=:silica_dissolution_rate,),
        ),
    )
end

function Agate.Parameters.parameter_definitions(::FixedStoichiometry)
    function volume_law(prefactor, exponent)
        law = AllometricParam(PowerLaw(); prefactor, exponent)
        return Parameter(DiameterIndexedVectorDefault(law; default=0))
    end

    nitrogen_to_carbon = 16 / 120
    phosphorus_to_carbon = 1 / 120
    iron_to_carbon = 0.001 / 120

    # Effective half-saturations use the original PicoEuk capacity in day⁻¹.
    # Combine the volume powers of uptake half-saturation, minimum quota and
    # inverse maximum uptake before applying any class-specific rate overrides.
    daily_capacity = 1.2066
    capacity_exponent = 0.28
    nitrate_prefactor = 0.17 * daily_capacity * 0.07 / 0.51
    nutrient_exponent = capacity_exponent + 0.27 - 0.17 + 0.27

    maximum_quantum_yield = 4e-5 # mmol C per µmol photons
    chlorophyll_specific_absorption = 0.02 # m² per mg Chl, Darwin3 without RADTRANS

    return (
        nitrogen_to_carbon=Parameter(nitrogen_to_carbon),
        phosphorus_to_carbon=Parameter(phosphorus_to_carbon),
        iron_to_carbon=Parameter(iron_to_carbon),
        diazotroph_iron_to_carbon=Parameter(0.004 / 120),
        silicon_to_carbon=Parameter(0.4),
        maximum_photosynthetic_rate=volume_law(daily_capacity / 86400, capacity_exponent),
        ammonium_half_saturation=volume_law(0.5 * nitrate_prefactor, nutrient_exponent),
        ammonium_inhibition=Parameter(4.6), # m³ per mmol N
        nitrate_half_saturation=volume_law(nitrate_prefactor, nutrient_exponent),
        phosphate_half_saturation=volume_law(
            nitrate_prefactor * phosphorus_to_carbon / nitrogen_to_carbon, nutrient_exponent
        ),
        iron_half_saturation=volume_law(
            nitrate_prefactor * iron_to_carbon / nitrogen_to_carbon, nutrient_exponent
        ),
        chlorophyll_specific_slope=Parameter(
            maximum_quantum_yield * chlorophyll_specific_absorption
        ),
        maximum_chlorophyll_ratio=Parameter(0.2),
        minimum_chlorophyll_ratio=Parameter(0.0),
        acclimation_rate=Parameter(1 / (2 * 86400)),
        minimum_par=Parameter(0.1),
        q10=Parameter(exp(10 * 0.0637)),
        reference_temperature=Parameter(20.0),
        silica_dissolution_rate=Parameter(1.5432e-7), # DarOne kPOSi in s⁻¹ at 20 °C
    )
end

end
