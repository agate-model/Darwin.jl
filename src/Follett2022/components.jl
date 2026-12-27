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
        Zoo=Plankton(; carbon_only_states..., composition=base_composition),
        Bact=Plankton(;
            carbon_only_states...,
            composition=base_composition,
            size_structure=(
                n=3, min_esd=0.41943737419241, max_esd=0.92186457388374, spacing=:log
            ),
        ),
        DIC=Pool(:carbon),
        ALK=Pool(:alkalinity),
        O2=Pool(:oxygen),
        NH4=Pool(:nitrogen),
        NO2=Pool(:nitrogen),
        NO3=Pool(:nitrogen),
        PO4=Pool(:phosphorus),
        FeT=Pool(:iron),
        DOC=Pool(:carbon),
        DON=Pool(:nitrogen),
        DOP=Pool(:phosphorus),
        DOFe=Pool(:iron),
        CDOM=Pool(:phosphorus),
        PIC=Pool(:carbon),
        POC=Pool(:carbon),
        PON=Pool(:nitrogen),
        POP=Pool(:phosphorus),
        POFe=Pool(:iron),
        POSi=Pool(:silicon),
        SiO2=Pool(:silicon),
    )
end

function Agate.ModelFamilies.default_plankton_pfts(::Follett2022)
    # DarOne c32–46 have size-selective diets. Only c47 is a generalist.
    return (;
        Zoo=(
            Zoo=(n=15, min_esd=4.4531479670318, max_esd=1103.2326999429, spacing=:log),
            ZooGeneralist=[1635.5624297898],
        ),
    )
end
