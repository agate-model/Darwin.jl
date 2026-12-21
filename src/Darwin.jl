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
    ExternalSource,
    Geider,
    Growth,
    Liebig,
    LinearMortality,
    LinearRemineralization,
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
nitrate. Diatom also requires silicate. Particulate silica dissolves at its 20 °C rate.
Temperature-dependent linear and quadratic mortality act on all 50 classes.
Mortality supplies dissolved and particulate organic matter and particulate silica.
This reduction uses a zero biomass floor and omits CDOM, grazing and calcification.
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

function Agate.ModelFamilies.component_definitions(::Follett2022)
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
        DOC=Pool(:carbon),
        DON=Pool(:nitrogen),
        DOP=Pool(:phosphorus),
        DOFe=Pool(:iron),
        POC=Pool(:carbon),
        PON=Pool(:nitrogen),
        POP=Pool(:phosphorus),
        POFe=Pool(:iron),
        POSi=Pool(:silicon),
        SiO2=Pool(:silicon),
    )
end

function Agate.ModelFamilies.process_definitions(::Follett2022)
    monod(resource, half_saturation) =
        NutrientResponse(Monod(); resource, bindings=(; half_saturation))

    # DarOne combNO = 1 shares one saturation denominator between nitrite and nitrate.
    nitrogen(ammonium_half_saturation, nitrate_half_saturation) = NutrientLimitation(
        CappedSum();
        responses=(
            ammonium=monod(:NH4, ammonium_half_saturation),
            oxidised=NutrientResponse(
                Wroblewski1977();
                resources=(:NO2, :NO3),
                inhibitor=:NH4,
                bindings=(
                    half_saturation=nitrate_half_saturation,
                    inhibition=:ammonium_inhibition,
                ),
            ),
        ),
    )
    diazotroph_nutrients = NutrientLimitation(
        Liebig();
        responses=(
            phosphorus=monod(:PO4, :diazotroph_phosphate_half_saturation),
            iron=monod(:FeT, :diazotroph_iron_half_saturation),
        ),
    )
    diatom_nutrients = NutrientLimitation(
        Liebig();
        responses=(
            nitrogen=nitrogen(
                :diatom_ammonium_half_saturation, :diatom_nitrate_half_saturation
            ),
            phosphorus=monod(:PO4, :diatom_phosphate_half_saturation),
            iron=monod(:FeT, :diatom_iron_half_saturation),
            silicon=monod(:SiO2, :silicate_half_saturation),
        ),
    )

    photoacclimation = Photoacclimation(Geider(); driver=:PAR)
    pigment_bindings = (
        alpha=:chlorophyll_specific_slope,
        minimum_chlorophyll_ratio=:minimum_chlorophyll_ratio,
        maximum_chlorophyll_ratio=:maximum_chlorophyll_ratio,
        acclimation_rate=:acclimation_rate,
        minimum_par=:minimum_par,
    )
    temperature(q10) = Temperature(
        Q10(:plankton); bindings=(; q10, reference_temperature=:reference_temperature)
    )

    function mixed_din_growth(
        plankton; maximum_rate, q10, ammonium, nitrate, phosphate, iron
    )
        nutrients = NutrientLimitation(
            Liebig();
            responses=(
                nitrogen=nitrogen(ammonium, nitrate),
                phosphorus=monod(:PO4, phosphate),
                iron=monod(:FeT, iron),
            ),
        )
        return Growth(
            photoacclimation;
            plankton,
            reference_resource=:DIC,
            additional_resources=(nitrogen=(:NH4, :NO2, :NO3), phosphorus=:PO4, iron=:FeT),
            factors=(; nutrients, temperature=temperature(q10)),
            bindings=(; maximum_rate, pigment_bindings...),
        )
    end

    function mortality(formulation, fraction; phototroph, zoo, bacteria)
        rates = (
            Pro=phototroph,
            Syn=phototroph,
            PicoEuk=phototroph,
            Cocco=phototroph,
            Diazo=phototroph,
            Tricho=phototroph,
            Diatom=phototroph,
            Dino=phototroph,
            Zoo=zoo,
            Bact=bacteria,
        )
        # Both routes deliver diatom silicon to opal, regardless of the organic split.
        products = Products(
            (
                particulate=(
                    carbon=:POC, nitrogen=:PON, phosphorus=:POP, iron=:POFe, silicon=:POSi
                ),
                dissolved=(
                    carbon=:DOC, nitrogen=:DON, phosphorus=:DOP, iron=:DOFe, silicon=:POSi
                ),
            );
            fractions=(particulate=fraction,),
            fraction_axes=(particulate=:plankton,),
        )
        return Mortality(
            formulation;
            plankton=keys(rates),
            factors=(temperature=temperature(:mortality_q10),),
            bindings=(rate=rates,),
            products,
        )
    end

    return (
        pro_syn_growth=mixed_din_growth(
            (:Pro, :Syn);
            maximum_rate=:pro_syn_maximum_photosynthetic_rate,
            q10=:pro_syn_q10,
            ammonium=:pro_syn_ammonium_half_saturation,
            nitrate=:pro_syn_nitrate_half_saturation,
            phosphate=:pro_syn_phosphate_half_saturation,
            iron=:pro_syn_iron_half_saturation,
        ),
        picoeuk_growth=mixed_din_growth(
            :PicoEuk;
            maximum_rate=:maximum_photosynthetic_rate,
            q10=:q10,
            ammonium=:ammonium_half_saturation,
            nitrate=:nitrate_half_saturation,
            phosphate=:phosphate_half_saturation,
            iron=:iron_half_saturation,
        ),
        cocco_growth=mixed_din_growth(
            :Cocco;
            maximum_rate=:cocco_maximum_photosynthetic_rate,
            q10=:cocco_q10,
            ammonium=:cocco_ammonium_half_saturation,
            nitrate=:cocco_nitrate_half_saturation,
            phosphate=:cocco_phosphate_half_saturation,
            iron=:cocco_iron_half_saturation,
        ),
        diazotroph_growth=Growth(
            photoacclimation;
            plankton=(:Diazo, :Tricho),
            reference_resource=:DIC,
            additional_resources=(nitrogen=ExternalSource(), phosphorus=:PO4, iron=:FeT),
            factors=(
                nutrients=diazotroph_nutrients, temperature=temperature(:diazotroph_q10)
            ),
            bindings=(;
                maximum_rate=:diazotroph_maximum_photosynthetic_rate, pigment_bindings...
            ),
        ),
        diatom_growth=Growth(
            photoacclimation;
            plankton=:Diatom,
            reference_resource=:DIC,
            additional_resources=(
                nitrogen=(:NH4, :NO2, :NO3), phosphorus=:PO4, iron=:FeT, silicon=:SiO2
            ),
            factors=(nutrients=diatom_nutrients, temperature=temperature(:diatom_q10)),
            bindings=(;
                maximum_rate=:diatom_maximum_photosynthetic_rate,
                pigment_bindings...,
                maximum_chlorophyll_ratio=:diatom_maximum_chlorophyll_ratio,
            ),
        ),
        dino_growth=mixed_din_growth(
            :Dino;
            maximum_rate=:dino_maximum_photosynthetic_rate,
            q10=:dino_q10,
            ammonium=:dino_ammonium_half_saturation,
            nitrate=:dino_nitrate_half_saturation,
            phosphate=:dino_phosphate_half_saturation,
            iron=:dino_iron_half_saturation,
        ),
        linear_mortality=mortality(
            LinearMortality(),
            :linear_mortality_export_fraction;
            phototroph=:phototroph_linear_mortality_rate,
            zoo=:heterotroph_linear_mortality_rate,
            bacteria=:heterotroph_linear_mortality_rate,
        ),
        quadratic_mortality=mortality(
            QuadraticMortality(),
            :quadratic_mortality_export_fraction;
            phototroph=:quadratic_mortality_rate,
            zoo=:zoo_quadratic_mortality_rate,
            bacteria=:quadratic_mortality_rate,
        ),
        silica_dissolution=Remineralization(
            LinearRemineralization();
            sources=:POSi,
            destination=:SiO2,
            bindings=(rate=:silica_dissolution_rate,),
        ),
    )
end

function Agate.Parameters.parameter_definitions(::Follett2022)
    function volume_law(prefactor, exponent)
        law = AllometricParam(PowerLaw(); prefactor, exponent)
        return Parameter(DiameterIndexedVectorDefault(law; default=0))
    end

    nitrogen_to_carbon = 16 / 120
    phosphorus_to_carbon = 1 / 120
    iron_to_carbon = 0.001 / 120
    diazotroph_iron_to_carbon = 0.004 / 120
    silicon_to_carbon = 0.4

    # Effective half-saturations use the original capacity in day⁻¹.
    # Combine the volume powers of uptake half-saturation, minimum quota and
    # inverse maximum uptake before applying any class-specific rate overrides.
    function growth_traits(; daily_capacity, capacity_exponent, iron_ratio)
        nitrate_prefactor = 0.17 * daily_capacity * 0.07 / 0.51
        nutrient_exponent = capacity_exponent + 0.27 - 0.17 + 0.27
        return (;
            maximum_rate=volume_law(daily_capacity / 86400, capacity_exponent),
            ammonium_half_saturation=volume_law(0.5 * nitrate_prefactor, nutrient_exponent),
            nitrate_half_saturation=volume_law(nitrate_prefactor, nutrient_exponent),
            phosphate_half_saturation=volume_law(
                nitrate_prefactor * phosphorus_to_carbon / nitrogen_to_carbon,
                nutrient_exponent,
            ),
            iron_half_saturation=volume_law(
                nitrate_prefactor * iron_ratio / nitrogen_to_carbon, nutrient_exponent
            ),
            nitrate_prefactor,
            nutrient_exponent,
        )
    end
    pro_syn = growth_traits(;
        daily_capacity=1.1063, capacity_exponent=0.28, iron_ratio=iron_to_carbon
    )
    picoeuk = growth_traits(;
        daily_capacity=1.2066, capacity_exponent=0.28, iron_ratio=iron_to_carbon
    )
    cocco = growth_traits(;
        daily_capacity=1.9454, capacity_exponent=-0.10, iron_ratio=iron_to_carbon
    )
    diazotroph = growth_traits(;
        daily_capacity=0.8083, capacity_exponent=-0.10, iron_ratio=diazotroph_iron_to_carbon
    )
    diatom = growth_traits(;
        daily_capacity=2.5383, capacity_exponent=-0.10, iron_ratio=iron_to_carbon
    )
    dino = growth_traits(;
        daily_capacity=1.3355, capacity_exponent=-0.10, iron_ratio=iron_to_carbon
    )

    # The tabulated EXPORTFRACMORT and EXPORTFRACMORT2 increase by 0.0313
    # per log-volume bin. Interpolate in log volume for custom diameters.
    function export_fraction(coefficients, diameter)
        bin = (log10(π * diameter^3 / 6) + 1.413) / 0.513
        return coefficients.first_fraction + coefficients.increment * bin
    end
    export_law = AllometricParam(export_fraction; first_fraction=0.0187, increment=0.0313)
    mortality_export = DiameterIndexedVectorDefault(export_law; default=0)

    maximum_quantum_yield = 4e-5 # mmol C per µmol photons
    chlorophyll_specific_absorption = 0.02 # m² per mg Chl, Darwin3 without RADTRANS

    return (
        nitrogen_to_carbon=Parameter(nitrogen_to_carbon),
        phosphorus_to_carbon=Parameter(phosphorus_to_carbon),
        iron_to_carbon=Parameter(iron_to_carbon),
        diazotroph_iron_to_carbon=Parameter(diazotroph_iron_to_carbon),
        silicon_to_carbon=Parameter(silicon_to_carbon),
        ammonium_inhibition=Parameter(4.6), # m³ per mmol N
        pro_syn_maximum_photosynthetic_rate=pro_syn.maximum_rate,
        pro_syn_ammonium_half_saturation=pro_syn.ammonium_half_saturation,
        pro_syn_nitrate_half_saturation=pro_syn.nitrate_half_saturation,
        pro_syn_phosphate_half_saturation=pro_syn.phosphate_half_saturation,
        pro_syn_iron_half_saturation=pro_syn.iron_half_saturation,
        maximum_photosynthetic_rate=picoeuk.maximum_rate,
        ammonium_half_saturation=picoeuk.ammonium_half_saturation,
        nitrate_half_saturation=picoeuk.nitrate_half_saturation,
        phosphate_half_saturation=picoeuk.phosphate_half_saturation,
        iron_half_saturation=picoeuk.iron_half_saturation,
        cocco_maximum_photosynthetic_rate=cocco.maximum_rate,
        cocco_ammonium_half_saturation=cocco.ammonium_half_saturation,
        cocco_nitrate_half_saturation=cocco.nitrate_half_saturation,
        cocco_phosphate_half_saturation=cocco.phosphate_half_saturation,
        cocco_iron_half_saturation=cocco.iron_half_saturation,
        diazotroph_maximum_photosynthetic_rate=diazotroph.maximum_rate,
        diazotroph_phosphate_half_saturation=diazotroph.phosphate_half_saturation,
        diazotroph_iron_half_saturation=diazotroph.iron_half_saturation,
        diatom_maximum_photosynthetic_rate=diatom.maximum_rate,
        diatom_ammonium_half_saturation=diatom.ammonium_half_saturation,
        diatom_nitrate_half_saturation=diatom.nitrate_half_saturation,
        diatom_phosphate_half_saturation=diatom.phosphate_half_saturation,
        diatom_iron_half_saturation=diatom.iron_half_saturation,
        silicate_half_saturation=volume_law(
            diatom.nitrate_prefactor * silicon_to_carbon / nitrogen_to_carbon,
            diatom.nutrient_exponent,
        ),
        dino_maximum_photosynthetic_rate=dino.maximum_rate,
        dino_ammonium_half_saturation=dino.ammonium_half_saturation,
        dino_nitrate_half_saturation=dino.nitrate_half_saturation,
        dino_phosphate_half_saturation=dino.phosphate_half_saturation,
        dino_iron_half_saturation=dino.iron_half_saturation,
        chlorophyll_specific_slope=Parameter(
            maximum_quantum_yield * chlorophyll_specific_absorption
        ),
        maximum_chlorophyll_ratio=Parameter(0.2),
        diatom_maximum_chlorophyll_ratio=Parameter(0.3),
        minimum_chlorophyll_ratio=Parameter(0.0),
        acclimation_rate=Parameter(1 / (2 * 86400)),
        minimum_par=Parameter(0.1),
        pro_syn_q10=Parameter(exp(10 * 0.0756)),
        q10=Parameter(exp(10 * 0.0637)),
        cocco_q10=Parameter(exp(10 * 0.0351)),
        diazotroph_q10=Parameter(exp(10 * 0.0756)),
        diatom_q10=Parameter(exp(10 * 0.0445)),
        dino_q10=Parameter(exp(10 * 0.0513)),
        reference_temperature=Parameter(20.0),
        mortality_q10=Parameter(exp(10 * 0.0438)),
        phototroph_linear_mortality_rate=Parameter(8e-7),
        heterotroph_linear_mortality_rate=Parameter(2e-7),
        quadratic_mortality_rate=Parameter(1e-7),
        # DarOne data.traits sets c32–36 and c37–47 separately.
        zoo_quadratic_mortality_rate=Parameter(vcat(fill(1e-7, 5), fill(1e-6, 11))),
        linear_mortality_export_fraction=Parameter(mortality_export),
        quadratic_mortality_export_fraction=Parameter(mortality_export),
        silica_dissolution_rate=Parameter(1.5432e-7), # DarOne kPOSi in s⁻¹ at 20 °C
    )
end

end
