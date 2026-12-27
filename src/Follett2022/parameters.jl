using Oceananigans.Units: day, second

@inline function feeding_preference(consumer, prey, traits)
    generalist = consumer.pft === :ZooGeneralist
    specificity = generalist ? zero(traits.feeding_specificity) : traits.feeding_specificity
    peak = generalist ? traits.generalist_palatability : traits.maximum_palatability
    protection = if !generalist && prey.pft in (:Cocco, :Diatom)
        traits.mineral_protection
    else
        zero(traits.mineral_protection)
    end
    optimum = traits.optimum_predator_prey_ratio
    if prey.pft === :Tricho
        optimum *= traits.tricho_diameter_multiplier
    end
    return allometric_palatability_log_gaussian(
        prey.diameter,
        consumer.diameter;
        optimum_predator_prey_ratio=optimum,
        specificity,
        protection,
        maximum_palatability=peak,
        minimum_palatability=traits.minimum_palatability,
        minimum_diameter_ratio=traits.minimum_diameter_ratio,
    )
end

# DarOne uses the same oxygen cost for every bacterial size class.
function Agate.Parameters.prepare_default(
    ::Val{:bacterial_oxygen_yield}, ::Follett2022, layout, parameter
)
    shape = parameter.storage_shape
    return params -> fill(inv(params.oxygen_per_bacterial_carbon), shape)
end

function Agate.Parameters.parameter_definitions(::Follett2022)
    function volume_law(prefactor, exponent)
        law = AllometricParam(PowerLaw(); prefactor, exponent)
        return Parameter(law)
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
            maximum_rate=volume_law(daily_capacity / day, capacity_exponent),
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
    mortality_export = AllometricParam(
        export_fraction; first_fraction=0.0187, increment=0.0313
    )

    maximum_quantum_yield = 4e-5 # mmol C per µmol photons
    chlorophyll_specific_absorption = 0.02 # m² per mg Chl, Darwin3 without RADTRANS

    # DarOne PALAT peaks six log-volume intervals apart, nine for Tricho.
    # Adjacent preferences are 0.3 of peak. The next (0.3^4) falls below 0.01.
    log_volume_step = 0.513 * log(10)
    feeding_traits = (
        optimum_predator_prey_ratio=ConstructionParameter(exp(6 * log_volume_step / 3)),
        tricho_diameter_multiplier=ConstructionParameter(exp(log_volume_step)),
        feeding_specificity=ConstructionParameter(-log(0.3) / log_volume_step^2),
        maximum_palatability=ConstructionParameter(1.0),
        mineral_protection=ConstructionParameter(0.1),
        generalist_palatability=ConstructionParameter(0.1),
        minimum_diameter_ratio=ConstructionParameter(5.0),
        minimum_palatability=ConstructionParameter(0.01),
    )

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
        acclimation_rate=Parameter(1 / (2 * day)),
        minimum_par=Parameter(0.1),
        pro_syn_q10=Parameter(exp(10 * 0.0756)),
        q10=Parameter(exp(10 * 0.0637)),
        cocco_q10=Parameter(exp(10 * 0.0351)),
        diazotroph_q10=Parameter(exp(10 * 0.0756)),
        diatom_q10=Parameter(exp(10 * 0.0445)),
        dino_q10=Parameter(exp(10 * 0.0513)),
        reference_temperature=Parameter(20.0),
        # Power laws reproducing the c48–50 overrides in data.traits.
        # The DOFe coefficient differs slightly from the DOC coefficient times Fe:C.
        bacterial_maximum_uptake_rate=volume_law(5.4 / day, 0.28),
        doc_half_saturation=volume_law(9.45, 0.65),
        don_half_saturation=volume_law(1.26, 0.65),
        dop_half_saturation=volume_law(0.07875, 0.65),
        dofe_half_saturation=volume_law(7.876638e-5, 0.65),
        bacterial_q10=Parameter(exp(10 * 0.0438)),
        bacterial_respired_fraction=Parameter(1 - 0.14), # DarOne YIELD = 0.14
        oxygen_per_bacterial_carbon=Parameter(467 / 106),
        bacterial_oxygen_yield=Parameter(
            DerivedDefault(
                Val(:bacterial_oxygen_yield); deps=(:oxygen_per_bacterial_carbon,)
            ),
        ),
        critical_oxygen=Parameter(6.0), # mmol O₂ m⁻³
        critical_nitrate=Parameter(0.01), # mmol N m⁻³
        denitrification_nitrate_per_phosphate=Parameter(104.0),
        oxygen_uptake_coefficient=Parameter(290.82 / day),
        feeding_traits...,
        palatability=Parameter(
            DerivedDefault(InteractionMatrix(feeding_preference); deps=keys(feeding_traits))
        ),
        # Power laws reproducing the GRAZEMAX overrides in data.traits.
        dino_maximum_grazing_rate=volume_law(12.61308227687442 / day, -0.144),
        zoo_maximum_grazing_rate=volume_law(15.766352846093 / day, -0.144),
        grazing_half_saturation=Parameter(5.0),
        minimum_prey_biomass=Parameter(1.2e-8), # mmol C m⁻³
        grazing_q10=Parameter(exp(10 * 0.0438)),
        assimilation_efficiency=Parameter(0.32),
        grazing_export_fraction=Parameter(0.4),
        mortality_q10=Parameter(exp(10 * 0.0438)),
        phototroph_minimum_biomass=Parameter(1.2e-18), # mmol C m⁻³
        heterotroph_minimum_biomass=Parameter(0.0),
        phototroph_linear_mortality_rate=Parameter(8e-7 / second),
        heterotroph_linear_mortality_rate=Parameter(2e-7 / second),
        quadratic_mortality_rate=Parameter(1e-7 / second),
        # DarOne data.traits sets c32–36 and c37–47 separately.
        zoo_quadratic_mortality_rate=Parameter(
            vcat(fill(1e-7 / second, 5), fill(1e-6 / second, 11))
        ),
        linear_mortality_export_fraction=Parameter(mortality_export),
        quadratic_mortality_export_fraction=Parameter(mortality_export),
        remineralization_q10=Parameter(exp(10 * 0.0438)),
        # Background turnover rates in s⁻¹ at 20 °C.
        doc_remineralization_rate=Parameter(5e-8 / second),
        don_remineralization_rate=Parameter(5e-8 / second),
        dop_remineralization_rate=Parameter(5e-8 / second),
        dofe_remineralization_rate=Parameter(5e-8 / second),
        poc_solubilization_rate=Parameter(1 / (30 * day)),
        pon_solubilization_rate=Parameter(1 / (30 * day)),
        pop_solubilization_rate=Parameter(1 / (30 * day)),
        pofe_solubilization_rate=Parameter(1 / (30 * day)),
        silica_dissolution_rate=Parameter(1.5432e-7 / second),
        oxygen_per_phosphate=Parameter(170.0),
        cocco_calcite_to_organic_carbon=Parameter(0.8),
        calcite_dissolution_rate=Parameter(1 / (300 * day)),
        alkalinity_per_calcite=Parameter(2.0),
        alkalinity_per_nitrate=Parameter(1.0),
        # DarOne scav_rat × scav_inter at 1 mmol C m⁻³ of POC.
        iron_scavenging_rate=Parameter(0.2 * 9.14351851851e-7 / second),
        iron_scavenging_exponent=Parameter(0.58),
        iron_ligand_concentration=Parameter(0.001), # mmol m⁻³
        iron_ligand_stability_constant=Parameter(2e5), # m³ mmol⁻¹
        cdom_fraction=Parameter(0.02),
        cdom_carbon_to_phosphorus=Parameter(120.0),
        cdom_nitrogen_to_phosphorus=Parameter(16.0),
        cdom_iron_to_phosphorus=Parameter(0.001),
        cdom_degradation_rate=Parameter(3.858e-8 / second),
        cdom_bleaching_rate=Parameter(1.9329e-6 / second),
        cdom_light_threshold=Parameter(60.0), # µmol photons m⁻² s⁻¹
        ammonium_oxidation_rate=Parameter(2 / day),
        nitrite_oxidation_rate=Parameter(0.1 / day),
        nitrification_light_threshold=Parameter(10.0), # µmol photons m⁻² s⁻¹
    )
end
