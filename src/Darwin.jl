"""
A Julia implementation of the Darwin3 ecosystem model built with Agate.jl.
"""
module Darwin

import Agate
using Agate.Components: Plankton, Pool
using Agate.ModelFamilies: AbstractModelFamily
using Agate.Parameters: Parameter
using Agate.Processes: LinearRemineralization, Remineralization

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
defines plankton size classes, states and elemental ratios. The only active process
is particulate silica dissolution at 20 °C. Plankton biomass and chlorophyll remain
constant. Keywords are forwarded to `Agate.Construction.construct`.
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
        POSi=Pool(:silicon),
        SiO2=Pool(:silicon),
    )
end

function Agate.ModelFamilies.process_definitions(::FixedStoichiometry)
    return (
        silica_dissolution=Remineralization(
            LinearRemineralization();
            sources=:POSi,
            destination=:SiO2,
            bindings=(rate=:silica_dissolution_rate,),
        ),
    )
end

function Agate.Parameters.parameter_definitions(::FixedStoichiometry)
    return (
        nitrogen_to_carbon=Parameter(16 / 120),
        phosphorus_to_carbon=Parameter(1 / 120),
        iron_to_carbon=Parameter(0.001 / 120),
        diazotroph_iron_to_carbon=Parameter(0.004 / 120),
        silicon_to_carbon=Parameter(0.4),
        silica_dissolution_rate=Parameter(1.5432e-7), # DarOne kPOSi in s⁻¹ at 20 °C
    )
end

end
