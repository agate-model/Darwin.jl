using Agate.Components: composition
using Agate.Diagnostics: GrazingGain, NPP, biogeochemical_diagnostics
using Agate.Introspection:
    interaction_matrix, pfts, plankton_diameters, plankton_tracers, tracer_indices
using Agate.ModelFamilies: component_definitions
using Agate.Runtime: ode_problem
using Darwin
using Oceananigans: Bounded, Flat, RectilinearGrid
using Oceananigans.Biogeochemistry: biogeochemical_drift_velocity
using Oceananigans.Units: day
using Test

include(joinpath(@__DIR__, "..", "validation", "darone", "tracers.jl"))
include(joinpath(@__DIR__, "..", "validation", "darone", "trait_tables.jl"))
include(joinpath(@__DIR__, "..", "validation", "darone", "fixtures.jl"))

# Measure compilation in CI without warming up the model before the tests.
macro ci_time(label, expression)
    get(ENV, "CI", "false") == "true" || return esc(expression)
    return :(@time $(esc(label)) $(esc(expression)))
end

include("reference.jl")
include("mortality.jl")
include("grazing.jl")
include("recycling.jl")
include("phototrophy.jl")

@ci_time "DarOne reference suite" @testset "DarOne fixed-stoichiometry reference" begin
    ref = load_fixture()
    picoeuk = load_fixture(joinpath(@__DIR__, "fixtures", "darone-picoeuk-v1"))
    @test picoeuk["sources"] == ref["sources"]
    @test picoeuk["traits_reference_sha256"] ==
        text_hash(joinpath(DARONE_FIXTURE, "reference.toml"))

    classes = ref["classes"]
    @test all(column -> length(column) == 50, values(classes))
    @test sum(classes["ISPHOTO"] .* classes["ISPRED"]) == 8

    names = ref["groups"]["GRP_NAMES"][classes["GROUP"]]
    ids = Symbol.(names, "_", classes["IGROUP"])
    # DarOne lists the generalist c47 as the last member of the Zoo group.
    replace!(ids, :Zoo_16 => :ZooGeneralist_1)
    photo = classes["ISPHOTO"] .== 1
    plankton = (; classes, names, ids, photo)

    model = @ci_time "First Darwin.construct()" Darwin.construct()
    @ci_time "Reference checks including silica" test_reference(
        model, ref, plankton, picoeuk
    )

    no_linear_mortality = (
        phototroph_linear_mortality_rate=0.0, heterotroph_linear_mortality_rate=0.0
    )
    no_quadratic_mortality = (
        quadratic_mortality_rate=0.0, zoo_quadratic_mortality_rate=0.0
    )
    test_grazing(model, ref, plankton, no_linear_mortality, no_quadratic_mortality)

    # Earlier controls were generated with GRAZEMAX set to zero.
    no_grazing = (dino_maximum_grazing_rate=0.0, zoo_maximum_grazing_rate=0.0)
    test_mortality(model, plankton, no_linear_mortality, no_quadratic_mortality, no_grazing)
    # The earlier CDOM and microbial-loop runs used scav_rat = 0.
    no_scavenging = (iron_scavenging_rate=0.0,)
    test_recycling(
        Darwin.construct(; parameter_overrides=(; no_grazing..., no_scavenging...))
    )

    growth_overrides = (;
        no_linear_mortality..., no_quadratic_mortality..., no_grazing..., no_scavenging...
    )
    growth_model = Darwin.construct(; parameter_overrides=growth_overrides)
    test_phototrophy(growth_model, plankton, picoeuk, growth_overrides)
    test_bacteria(growth_model)
    test_denitrification(growth_model, plankton)
    test_microbial_loop(Darwin.construct(; parameter_overrides=no_scavenging))
    test_iron(model)
end

include("column.jl")
