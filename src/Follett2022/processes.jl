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

    bacterial_substrates = NutrientLimitation(
        Liebig();
        responses=(
            carbon=monod(:DOC, :doc_half_saturation),
            nitrogen=monod(:DON, :don_half_saturation),
            phosphorus=monod(:DOP, :dop_half_saturation),
            iron=monod(:DOFe, :dofe_half_saturation),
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
    temperature(q10, axis=:plankton) = Temperature(
        Q10(axis); bindings=(; q10, reference_temperature=:reference_temperature)
    )
    bacterial_oxygen_limit = GrowthRateLimit(
        Linear();
        resource=:O2,
        rate_basis=:retained,
        bindings=(
            uptake_coefficient=:oxygen_uptake_coefficient,
            resource_yield=:bacterial_oxygen_yield,
        ),
    )

    oxygen_production = (PO4=FluxCoupling(; gains=(O2=:oxygen_per_phosphate,)),)
    # Bacterial growth has its own oxygen limit, independent of the respiration threshold.
    oxic = (oxygen=Threshold(>; any_of=(O2=:critical_oxygen,)),)
    bacterial_respiration = FluxCoupling(;
        losses=(O2=:oxygen_per_bacterial_carbon,), factors=oxic
    )
    # Bacteria share the low-oxygen products but have their own oxygen demand.
    ammonium_release = CoupledProduct(
        :NH4; factors=(oxygen=Threshold(>=; any_of=(O2=:critical_oxygen,)),)
    )
    nitrate = :denitrification_nitrate_per_phosphate
    denitrification = FluxCoupling(;
        losses=(NO3=nitrate,),
        gains=(ALK=(nitrate, :alkalinity_per_nitrate),),
        factors=(oxygen=Threshold(<; any_of=(O2=:critical_oxygen,)),),
    )
    bacterial_phosphate = CoupledProduct(:PO4; couplings=(; denitrification))
    oxygen_demand = FluxCoupling(; losses=(O2=:oxygen_per_phosphate,), factors=oxic)
    phosphate_release = CoupledProduct(
        :PO4; couplings=(; oxic=oxygen_demand, denitrification)
    )
    din_couplings = (;
        oxygen_production..., NO3=FluxCoupling(; gains=(ALK=:alkalinity_per_nitrate,))
    )
    # Calcite stays attached to Cocco during growth.
    calcification = FluxCoupling(;
        losses=(
            DIC=:cocco_calcite_to_organic_carbon,
            ALK=(:cocco_calcite_to_organic_carbon, :alkalinity_per_calcite),
        ),
    )

    function mixed_din_growth(
        plankton;
        maximum_rate,
        q10,
        ammonium,
        nitrate,
        phosphate,
        iron,
        couplings=din_couplings,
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
            couplings,
            bindings=(; maximum_rate, pigment_bindings...),
        )
    end

    # CDOM formation follows the phosphorus flux even when the products
    # have different C:P, N:P or Fe:P ratios from CDOM.
    cdom_ratios = (
        DOC=:cdom_carbon_to_phosphorus,
        DON=:cdom_nitrogen_to_phosphorus,
        DOFe=:cdom_iron_to_phosphorus,
    )
    dissolved_phosphorus = CoupledProduct(
        :DOP; divert_to=:CDOM, fraction=:cdom_fraction, losses=cdom_ratios
    )
    cdom_release = CoupledProduct(:DOP; gains=cdom_ratios)

    function mortality_parameters(phototroph, zoo, bacteria)
        return (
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
    end

    minimum_biomass = mortality_parameters(
        :phototroph_minimum_biomass,
        :heterotroph_minimum_biomass,
        :heterotroph_minimum_biomass,
    )
    # Both routes deliver diatom silicon to opal, regardless of the organic split.
    function organic_products(fraction; fraction_axes=(;))
        return Products(
            (
                particulate=(
                    carbon=:POC, nitrogen=:PON, phosphorus=:POP, iron=:POFe, silicon=:POSi
                ),
                dissolved=(
                    carbon=:DOC,
                    nitrogen=:DON,
                    phosphorus=dissolved_phosphorus,
                    iron=:DOFe,
                    silicon=:POSi,
                ),
            );
            fractions=(particulate=fraction,),
            fraction_axes,
        )
    end

    # Attached calcite follows gross Cocco carbon loss before the organic split.
    calcite_release = (Cocco=FluxCoupling(; gains=(PIC=:cocco_calcite_to_organic_carbon,)),)

    function grazing(consumer, maximum_rate)
        return Consumption(
            PreferentialGrazing();
            consumers=consumer,
            resources=(
                :Pro, :Syn, :PicoEuk, :Cocco, :Diazo, :Tricho, :Diatom, :Dino, :Zoo, :Bact
            ),
            assimilation_basis=:consumer,
            fixed_links=true,
            factors=(temperature=temperature(:grazing_q10, :consumer),),
            couplings=calcite_release,
            bindings=(;
                maximum_rate,
                half_saturation=:grazing_half_saturation,
                minimum_prey=:minimum_prey_biomass,
                palatability=:palatability,
                assimilation=:assimilation_efficiency,
            ),
            unassimilated_products=organic_products(:grazing_export_fraction),
        )
    end

    function mortality(formulation, fraction; phototroph, zoo, bacteria)
        rates = mortality_parameters(phototroph, zoo, bacteria)
        return Mortality(
            formulation;
            plankton=keys(rates),
            factors=(temperature=temperature(:mortality_q10),),
            couplings=calcite_release,
            bindings=(; rate=rates, minimum_biomass),
            products=organic_products(fraction; fraction_axes=(particulate=:plankton,)),
        )
    end

    recycling_temperature = Temperature(
        Q10();
        bindings=(q10=:remineralization_q10, reference_temperature=:reference_temperature),
    )
    bleaching_light = Light(
        LinearSaturation(); driver=:PAR, bindings=(light_threshold=:cdom_light_threshold,)
    )
    nitrification_light = Light(
        LinearInhibition();
        driver=:PAR,
        bindings=(light_threshold=:nitrification_light_threshold,),
    )
    # Only background turnover requires an available electron acceptor.
    acceptors = (O2=:critical_oxygen, NO3=:critical_nitrate)
    recycling_factors = (
        temperature=recycling_temperature, acceptor=Threshold(>=; any_of=acceptors)
    )
    turnover(source, destination, rate; factors=recycling_factors) =
        Remineralization(Linear(); sources=source, destination, factors, bindings=(; rate))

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
            couplings=(; din_couplings..., DIC=calcification),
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
            couplings=oxygen_production,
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
            couplings=din_couplings,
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
        bacterial_growth=Growth(;
            plankton=:Bact,
            reference_resource=:DOC,
            additional_resources=(nitrogen=:DON, phosphorus=:DOP, iron=:DOFe),
            factors=(
                nutrients=bacterial_substrates, temperature=temperature(:bacterial_q10)
            ),
            rate_limit=bacterial_oxygen_limit,
            couplings=(Bact=bacterial_respiration,),
            bindings=(
                maximum_rate=:bacterial_maximum_uptake_rate,
                product_fraction=:bacterial_respired_fraction,
            ),
            products=Products((
                inorganic=(
                    carbon=:DIC,
                    nitrogen=ammonium_release,
                    phosphorus=bacterial_phosphate,
                    iron=:FeT,
                ),
            )),
        ),
        dino_grazing=grazing(:Dino, :dino_maximum_grazing_rate),
        zoo_grazing=grazing(:Zoo, :zoo_maximum_grazing_rate),
        linear_mortality=mortality(
            Linear(),
            :linear_mortality_export_fraction;
            phototroph=:phototroph_linear_mortality_rate,
            zoo=:heterotroph_linear_mortality_rate,
            bacteria=:heterotroph_linear_mortality_rate,
        ),
        quadratic_mortality=mortality(
            Quadratic(),
            :quadratic_mortality_export_fraction;
            phototroph=:quadratic_mortality_rate,
            zoo=:zoo_quadratic_mortality_rate,
            bacteria=:quadratic_mortality_rate,
        ),
        doc_remineralization=turnover(:DOC, :DIC, :doc_remineralization_rate),
        don_remineralization=turnover(:DON, ammonium_release, :don_remineralization_rate),
        dop_remineralization=turnover(:DOP, phosphate_release, :dop_remineralization_rate),
        dofe_remineralization=turnover(:DOFe, :FeT, :dofe_remineralization_rate),
        iron_scavenging=Loss(
            ParticleScavenging();
            source=:FeT,
            particles=:POC,
            bindings=(
                rate=:iron_scavenging_rate,
                exponent=:iron_scavenging_exponent,
                ligand_concentration=:iron_ligand_concentration,
                stability_constant=:iron_ligand_stability_constant,
            ),
        ),
        poc_solubilization=turnover(:POC, :DOC, :poc_solubilization_rate),
        pon_solubilization=turnover(:PON, :DON, :pon_solubilization_rate),
        pop_solubilization=turnover(:POP, dissolved_phosphorus, :pop_solubilization_rate),
        pofe_solubilization=turnover(:POFe, :DOFe, :pofe_solubilization_rate),
        silica_dissolution=turnover(:POSi, :SiO2, :silica_dissolution_rate),
        calcite_dissolution=turnover(
            :PIC,
            CoupledProduct(:DIC; gains=(ALK=:alkalinity_per_calcite,)),
            :calcite_dissolution_rate;
            factors=(;),
        ),
        cdom_degradation=turnover(:CDOM, cdom_release, :cdom_degradation_rate),
        cdom_bleaching=turnover(
            :CDOM,
            cdom_release,
            :cdom_bleaching_rate;
            factors=(temperature=recycling_temperature, light=bleaching_light),
        ),
        ammonium_oxidation=turnover(
            :NH4, :NO2, :ammonium_oxidation_rate; factors=(light=nitrification_light,)
        ),
        nitrite_oxidation=turnover(
            :NO2,
            CoupledProduct(:NO3; losses=(ALK=:alkalinity_per_nitrate,)),
            :nitrite_oxidation_rate;
            factors=(light=nitrification_light,),
        ),
    )
end
