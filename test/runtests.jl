using Agate.Components: composition
using Agate.Introspection: pfts, plankton_diameters, plankton_tracers, tracer_indices
using Agate.ModelFamilies: component_definitions
using Agate.Runtime: ode_problem
using Darwin
using Test

include(joinpath(@__DIR__, "..", "validation", "darone", "tracers.jl"))

@testset "DarOne tracer mapping" begin
    ptracers = Dict{String,Any}("PTRACERS_numInUse" => 101)
    diagnostics = Dict{String,Any}(
        "filename(1)" => "3d",
        "filename(2)" => "chl",
        "fields(73,1)" => "PP",
        "fields(50,8)" => ["GR0050  "],
    )
    fields = ["TRAC" * string(i; pad=2) for i in 1:99]
    append!(fields, ["TRAC0a", "TRAC0b"])
    for i in eachindex(fields)
        ptracers["PTRACERS_names($i)"] = "state$i"
        ptracers["PTRACERS_units($i)"] = i <= 70 ? "mmol C/m^3" : "mg Chl a/m^3"
        # Alternate streams to catch hard-coded assumptions about tracer order.
        stream = isodd(i) ? 1 : 2
        diagnostics["fields($(cld(i, 2)),$stream)"] = fields[i] * "  "
    end

    tracers = tracer_map(ptracers, diagnostics)
    @test [tracers["state$i"]["field"] for i in 1:101] == fields
    @test tracers["state70"]["stream"] == "chl"
    @test tracers["state71"]["stream"] == "3d"
    @test tracers["state101"]["units"] == "mg Chl a/m^3"

    diagnostics["fields(51,1)"] = "TRAC0a"
    @test_throws "Duplicate diagnostic" tracer_map(ptracers, diagnostics)
    delete!(diagnostics, "fields(51,1)")
    @test_throws "Missing diagnostic TRAC0b" tracer_map(ptracers, diagnostics)
end

include(joinpath(@__DIR__, "..", "validation", "darone", "trait_tables.jl"))

@testset "DarOne trait arrays" begin
    @test trait_values("3*1", 3, Int) == [1, 1, 1]
    @test_throws "Expected 3" trait_values("2*0.0", 3)
    @test_throws "Unexpected repeat" trait_values("4*0.0", 3)
    rows = feeding_rows(Any[0.0, 0.27, "2*0.0"], ["c01", "c02"])
    @test rows["c02"][1] == 0.27
    @test rows["c01"][2] == 0.0
end

include(joinpath(@__DIR__, "..", "validation", "darone", "fixtures.jl"))

@testset "DarOne fixed-stoichiometry reference" begin
    ref = load_fixture()
    picoeuk = load_fixture(joinpath(@__DIR__, "fixtures", "darone-picoeuk-v1"))
    @test picoeuk["sources"] == ref["sources"]
    @test picoeuk["traits_reference_sha256"] ==
        text_hash(joinpath(DARONE_FIXTURE, "reference.toml"))

    classes, feeding = ref["classes"], ref["feeding"]
    @test all(column -> length(column) == 50, values(classes))
    @test sum(classes["ISPHOTO"] .* classes["ISPRED"]) == 8

    model = Darwin.construct()
    @testset "Agate plankton" begin
        named = Darwin.construct(:FixedStoichiometry)
        @test pfts(named) == pfts(model)
        @test named.parameters == model.parameters
        @test_throws ArgumentError Darwin.construct(:Unknown)

        names = ref["groups"]["GRP_NAMES"][classes["GROUP"]]
        ids = Symbol.(names, "_", classes["IGROUP"])
        @test collect(Iterators.flatten(values(pfts(model)))) == ids
        volumes = (π / 6) .* plankton_diameters(model) .^ 3
        @test all(isapprox.(volumes, classes["BIOVOL"]; rtol=1e-12))

        photo = classes["ISPHOTO"] .== 1
        expected_tracers = vcat(
            ids[.!photo],
            Symbol.(ids[photo], "_carbon"),
            Symbol.(ids[photo], "_chlorophyll"),
        )
        @test sort(plankton_tracers(model)) == sort(expected_tracers)

        # Check each ratio on the classes that actually bind it. A missing
        # element (e.g. silicon outside diatoms) must be zero in DarOne.
        groups = component_definitions(Darwin.FixedStoichiometry())
        ratios = [composition(groups[Symbol(name)]) for name in names]
        for (element, field) in (
            (:nitrogen, "R_NC"),
            (:phosphorus, "R_PC"),
            (:iron, "R_FEC"),
            (:silicon, "R_SIC"),
        )
            bindings = [get(r, element, nothing) for r in ratios]
            for binding in unique(bindings)
                expected = classes[field][bindings .== binding]
                if isnothing(binding)
                    @test all(iszero, expected)
                else
                    @test model.parameters[binding] ≈ expected
                end
            end
        end
    end

    palat = feeding["PALAT"]
    @test sum(count(>(0), row) for row in values(palat)) == 239
    @test palat["c15"][36] == 0.27 && palat["c36"][15] == 0
    swapped = deepcopy(palat)
    swapped["c15"][36], swapped["c36"][15] = palat["c36"][15], palat["c15"][36]
    @test_throws "c15[36]" compare_reference(palat, swapped)

    @testset "Silica dissolution at 20 °C" begin
        box = ref["silicon"]
        step = box["step_seconds"]
        @test box["time_seconds"] == [0, step] == [0, 10800]
        @test box["temperature_C"] == 20 && box["nsubtime"] == 1
        @test box["stock"] == Dict("POSi" => [1, 1], "SiO2" => [0, 0])
        @test only(diff(box["cycling"]["SiO2"])) > 0
        indices = tracer_indices(model)

        # Stock DarOne suppresses both net tendencies after computing dissolution.
        for (mode, fixed_tracers) in (("stock", (:POSi, :SiO2)), ("cycling", ()))
            reference = box[mode]
            initial = zeros(length(indices))
            initial[indices.POSi] = first(reference["POSi"])
            initial[indices.SiO2] = first(reference["SiO2"])
            problem = ode_problem(model, initial, step; fixed_tracers)
            tendency = similar(problem.u0)
            problem.f(tendency, problem.u0, problem.p, 0.0)

            # Match DarOne's single explicit biological step.
            particulate = step * tendency[indices.POSi]
            dissolved = step * tendency[indices.SiO2]
            @test particulate ≈ only(diff(reference["POSi"])) atol = 1e-13 rtol = 0
            @test dissolved ≈ only(diff(reference["SiO2"])) atol = 1e-13 rtol = 0
            @test particulate + dissolved ≈ 0 atol = 1e-13
        end
    end
end
