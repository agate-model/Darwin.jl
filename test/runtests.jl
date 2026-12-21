using Agate.Components: composition
using Agate.Diagnostics: NPP, biogeochemical_diagnostics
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

    names = ref["groups"]["GRP_NAMES"][classes["GROUP"]]
    ids = Symbol.(names, "_", classes["IGROUP"])
    photo = classes["ISPHOTO"] .== 1
    model = Darwin.construct()
    @testset "Agate plankton" begin
        named = Darwin.construct(:Follett2022)
        @test pfts(named) == pfts(model)
        @test named.parameters == model.parameters
        @test_throws ArgumentError Darwin.construct(:Unknown)

        @test collect(Iterators.flatten(values(pfts(model)))) == ids
        volumes = (π / 6) .* plankton_diameters(model) .^ 3
        @test all(isapprox.(volumes, classes["BIOVOL"]; rtol=1e-12))

        expected_tracers = vcat(
            ids[.!photo],
            Symbol.(ids[photo], "_carbon"),
            Symbol.(ids[photo], "_chlorophyll"),
        )
        @test sort(plankton_tracers(model)) == sort(expected_tracers)

        # Check each ratio on the classes that actually bind it. A missing
        # element (e.g. silicon outside diatoms) must be zero in DarOne.
        groups = component_definitions(Darwin.Follett2022())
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
            auxiliary = (temperature=box["temperature_C"], PAR=0.0)
            problem = ode_problem(model, initial, step; fixed_tracers, auxiliary)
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

    @testset "Active phototroph traits" begin
        parameters = model.parameters
        # PicoEuk uses the original unprefixed parameter names.
        for (prefix, bins) in (
            ("pro_syn_", 1:2),
            ("", 3:4),
            ("cocco_", 5:9),
            ("diatom_", 15:23),
            ("dino_", 24:31),
        )
            for (name, field) in (
                (:maximum_photosynthetic_rate, "PCMAX"),
                (:ammonium_half_saturation, "KSATNH4"),
                (:nitrate_half_saturation, "KSATNO3"),
                (:phosphate_half_saturation, "KSATPO4"),
                (:iron_half_saturation, "KSATFET"),
            )
                @test parameters[Symbol(prefix, name)] ≈ classes[field][bins] rtol = 1e-12
            end
            @test parameters[Symbol(prefix, :q10)] ≈
                exp.(10 .* classes["PHYTOTEMPAE"][bins])
        end
        @test all(==(parameters.ammonium_inhibition), classes["AMMINHIB"][[1:9; 15:31]])
        @test parameters.silicate_half_saturation ≈ classes["KSATSIO2"][15:23] rtol = 1e-12

        for (name, field) in (
            (:diazotroph_maximum_photosynthetic_rate, "PCMAX"),
            (:diazotroph_phosphate_half_saturation, "KSATPO4"),
            (:diazotroph_iron_half_saturation, "KSATFET"),
        )
            @test parameters[name] ≈ classes[field][10:14] rtol = 1e-12
        end
        @test parameters.diazotroph_q10 ≈ exp.(10 .* classes["PHYTOTEMPAE"][10:14])

        # Diatoms share the scalar-light slope and minimum Chl:C but have a higher ceiling.
        slope = only(unique(picoeuk["ALPHA_MEAN"]))
        minimum_ratio = only(unique(picoeuk["CHL2CMIN"]))
        @test parameters.chlorophyll_specific_slope ≈ fill(slope, count(photo)) rtol = 1e-12
        @test parameters.minimum_chlorophyll_ratio == fill(minimum_ratio, count(photo))
        @test parameters.maximum_chlorophyll_ratio ≈ classes["CHL2CMAX"][[1:14; 24:31]]
        @test parameters.diatom_maximum_chlorophyll_ratio ≈ classes["CHL2CMAX"][15:23]
        @test parameters.acclimation_rate ≈ classes["ACCLIMTIMESCL"][photo]
    end

    no_linear_mortality = (
        phototroph_linear_mortality_rate=0.0, heterotroph_linear_mortality_rate=0.0
    )
    no_quadratic_mortality = (
        quadratic_mortality_rate=0.0, zoo_quadratic_mortality_rate=0.0
    )

    @testset "Mortality and organic products" begin
        parameters = model.parameters
        @test parameters.phototroph_linear_mortality_rate == classes["MORT"][photo]
        @test parameters.heterotroph_linear_mortality_rate == classes["MORT"][.!photo]
        zoo = names .== "Zoo"
        @test parameters.quadratic_mortality_rate == classes["MORT2"][.!zoo]
        @test parameters.zoo_quadratic_mortality_rate == classes["MORT2"][zoo]
        @test parameters.linear_mortality_export_fraction ≈ classes["EXPORTFRACMORT"] rtol =
            1e-12
        @test parameters.quadratic_mortality_export_fraction ≈ classes["EXPORTFRACMORT2"] rtol =
            1e-12

        box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-mortality-v1"))
        step = box["step_seconds"]
        indices = tracer_indices(model)
        active = box["classes"]
        carbon = [indices[photo[i] ? Symbol(ids[i], :_carbon) : ids[i]] for i in active]
        pigment = [indices[Symbol(ids[i], :_chlorophyll)] for i in active if photo[i]]
        start = zeros(length(indices))
        start[carbon] .= box["initial_carbon"]
        start[pigment] .= box["initial_chlorophyll"]
        for (pool, concentration) in box["supply"]
            start[indices[Symbol(pool)]] = concentration
        end

        # The default export fractions coincide. Change just the quadratic
        # fraction for c10 so the two product routes can be distinguished.
        controls = (
            linear=no_quadratic_mortality,
            quadratic=no_linear_mortality,
            split=(quadratic_mortality_export_fraction=(Diazo_1=0.75,),),
        )
        @testset "$name" for (name, control) in pairs(controls)
            case = box["cases"][string(name)]
            drivers = (temperature=case["temperature_C"], PAR=box["reaction_par_uEin_m2_s"])
            # Suppress dark pigment acclimation to isolate mortality.
            settings = (; acclimation_rate=0.0, control...)
            losses = Darwin.construct(; parameter_overrides=settings)
            run = ode_problem(losses, start, step; auxiliary=drivers)
            tendency = similar(start)
            run.f(tendency, run.u0, run.p, 0.0)

            for (field, tracers) in (("carbon", carbon), ("chlorophyll", pigment))
                for (i, tracer) in enumerate(tracers)
                    change = step * tendency[tracer]
                    expected = case[field][i] - start[tracer]
                    @test change ≈ expected atol = 8eps(start[tracer]) rtol = 1e-12
                end
            end
            for (pool, product) in case["products"]
                @test step * tendency[indices[Symbol(pool)]] ≈ product rtol = 1e-12
            end
            @test all(
                iszero(tendency[indices[Symbol(pool)]]) for pool in keys(box["supply"])
            )
        end
    end

    # The original growth controls were generated with both mortality rates zero.
    model = Darwin.construct(;
        parameter_overrides=(; no_linear_mortality..., no_quadratic_mortality...)
    )

    @testset "PicoEuk phototrophy" begin
        # Use the balanced pigments and the light entering the first reaction.
        auxiliary = (
            temperature=picoeuk["temperature_C"], PAR=picoeuk["reaction_par_uEin_m2_s"]
        )
        tracers = (
            c03=:PicoEuk_1_carbon,
            Chl03=:PicoEuk_1_chlorophyll,
            c04=:PicoEuk_2_carbon,
            Chl04=:PicoEuk_2_chlorophyll,
            DIC=:DIC,
            NO3=:NO3,
            PO4=:PO4,
            FeT=:FeT,
        )
        indices = tracer_indices(model)
        initial = zeros(length(indices))
        for (name, tracer) in pairs(tracers)
            initial[indices[tracer]] = first(picoeuk["state"][string(name)])
        end

        step = only(diff(picoeuk["time_seconds"]))
        problem = ode_problem(model, initial, step; auxiliary)
        tendency = similar(problem.u0)
        problem.f(tendency, problem.u0, problem.p, 0.0)
        for (name, tracer) in pairs(tracers)
            before, after = picoeuk["state"][string(name)]
            change = step * tendency[indices[tracer]]
            @test change ≈ after - before atol = 8eps(before) rtol = 1e-12
        end
        @test all(
            iszero(tendency[i]) for
            (tracer, i) in pairs(indices) if tracer ∉ values(tracers)
        )

        for name in ("c03", "c04")
            tracer = tracers[Symbol(name)]
            for (specific, field) in ((false, "pp_mmol_C_m3_s"), (true, "pc_per_s"))
                rate = biogeochemical_diagnostics(model, NPP; tracer, specific)
                observed = only(rate(model, initial; auxiliary))
                @test observed ≈ picoeuk[field][name] rtol = 1e-12
            end
        end

        # DarOne PC0003 (s⁻¹) with the fixture pigments supplied explicitly,
        # darwin_chlInitBalanced off and one input changed per run.
        pc = biogeochemical_diagnostics(model, NPP; tracer=tracers.c03, specific=true)
        cold = (; auxiliary..., temperature=10.0)
        @test only(pc(model, initial; auxiliary=cold)) ≈ 5.705097205866662e-6 rtol = 1e-12
        for (resource, concentration, expected) in
            ((:PO4, 5e-4, 2.804928071678799e-6), (:FeT, 1e-6, 4.271833499135596e-6))
            depleted = copy(initial)
            depleted[indices[resource]] = concentration
            @test only(pc(model, depleted; auxiliary)) ≈ expected rtol = 1e-12
        end

        @testset "PicoEuk light history" begin
            history = load_fixture(
                joinpath(@__DIR__, "fixtures", "darone-picoeuk-history-v1")
            )
            par = history["reaction_par_uEin_m2_s"]
            Δt = history["step_seconds"]
            forcing = (temperature=history["temperature_C"], PAR=t -> par[1 + Int(t / Δt)])
            start = zeros(length(indices))
            for (name, tracer) in pairs(tracers)
                start[indices[tracer]] = history["initial"][string(name)]
            end

            # Match DarOne's three-hour Euler steps on the original forcing clock.
            function trajectory(u0, first_step)
                span = (first_step * Δt, length(par) * Δt)
                run = ode_problem(model, u0, span; auxiliary=forcing)
                states = [run.u0]
                du = similar(u0)
                for i in first_step:(length(par) - 1)
                    u = last(states)
                    run.f(du, u, run.p, i * Δt)
                    push!(states, u .+ Δt .* du)
                end
                return states
            end

            continuous = trajectory(start, 0)
            for (name, tracer) in pairs(tracers)
                expected = history["state"][string(name)]
                for (j, i) in enumerate(history["checkpoint_steps"])
                    @test continuous[i + 1][indices[tracer]] ≈ expected[j] rtol = 1e-12
                end
            end

            # Compare specific production on entry to low light at days 0 and 3.
            for name in (:c03, :c04)
                rate = biogeochemical_diagnostics(
                    model, NPP; tracer=tracers[name], specific=true
                )
                for (j, i) in enumerate(history["low_light_steps"])
                    value = only(
                        rate(model, continuous[i + 1]; auxiliary=forcing, t=i * Δt)
                    )
                    @test value ≈ history["pc_per_s"][string(name)][j] rtol = 1e-12
                end
            end

            # Resume halfway through high light, retaining the accumulated pigment.
            midpoint = length(par) ÷ 2
            saved = copy(continuous[midpoint + 1])
            @test trajectory(saved, midpoint) == continuous[(midpoint + 1):end]
        end

        @testset "PicoEuk nitrogen controls" begin
            din = load_fixture(joinpath(@__DIR__, "fixtures", "darone-picoeuk-din-v1"))
            drivers = (temperature=din["temperature_C"], PAR=din["reaction_par_uEin_m2_s"])
            start = zeros(length(indices))
            for (name, value) in din["initial"]
                start[indices[tracers[Symbol(name)]]] = value
            end

            @testset "$name" for name in keys(din["cases"])
                case = din["cases"][name]
                for (pool, concentration) in case["supply"]
                    start[indices[Symbol(pool)]] = concentration
                end
                run = ode_problem(model, start, din["step_seconds"]; auxiliary=drivers)
                run.f(tendency, run.u0, run.p, 0.0)
                for (pool, uptake) in case["uptake"]
                    @test -tendency[indices[Symbol(pool)]] ≈ uptake rtol = 1e-12
                end
                for (carbon, pigment) in ((:c03, :Chl03), (:c04, :Chl04))
                    growth = tendency[indices[tracers[carbon]]]
                    @test growth ≈ case["production"][string(carbon)] rtol = 1e-12
                    i = indices[tracers[pigment]]
                    change = din["step_seconds"] * tendency[i]
                    expected = case["chlorophyll"][string(pigment)] - start[i]
                    @test change ≈ expected atol = 8eps(start[i]) rtol = 1e-12
                end
            end
        end
    end

    @testset "Diazo and Tricho nitrogen fixation" begin
        fixation = load_fixture(joinpath(@__DIR__, "fixtures", "darone-fixation-v1"))
        drivers = (
            temperature=fixation["temperature_C"], PAR=fixation["reaction_par_uEin_m2_s"]
        )
        step = fixation["step_seconds"]
        indices = tracer_indices(model)
        groups = pfts(model)
        fixers = (groups.Diazo..., groups.Tricho...)
        carbon = [indices[Symbol(name, :_carbon)] for name in fixers]
        pigment = [indices[Symbol(name, :_chlorophyll)] for name in fixers]

        # DarOne has already applied its fresh-start scaling to both inventories.
        initial = fixation["initial"]
        start = zeros(length(indices))
        start[carbon] .= initial["carbon"]
        start[pigment] .= initial["chlorophyll"]
        start[indices.DIC] = initial["DIC"]
        start[indices.PO4] = initial["PO4"]
        tendency = similar(start)

        @testset "$name" for name in keys(fixation["cases"])
            case = fixation["cases"][name]
            for (pool, concentration) in case["supply"]
                start[indices[Symbol(pool)]] = concentration
            end
            run = ode_problem(model, start, step; auxiliary=drivers)
            run.f(tendency, run.u0, run.p, 0.0)
            for (pool, uptake) in case["uptake"]
                @test -tendency[indices[Symbol(pool)]] ≈ uptake rtol = 1e-12
            end
            @test -tendency[indices.DIC] ≈ sum(case["production"]) rtol = 1e-12
            for i in eachindex(fixers)
                @test tendency[carbon[i]] ≈ case["production"][i] rtol = 1e-12
                change = step * tendency[pigment[i]]
                expected = case["chlorophyll"][i] - start[pigment[i]]
                @test change ≈ expected atol = 8eps(start[pigment[i]]) rtol = 1e-12
            end

            # The net gain in biomass N plus dissolved inorganic N is external fixation.
            biomass_nitrogen = sum(
                tendency[carbon] .* model.parameters.nitrogen_to_carbon[10:14]
            )
            din = tendency[indices.NH4] + tendency[indices.NO2] + tendency[indices.NO3]
            @test biomass_nitrogen + din ≈ case["Nfix"] rtol = 1e-12
        end
    end

    @testset "Equal-diameter DarOne controls" begin
        boxes = load_fixture(joinpath(@__DIR__, "fixtures", "darone-equal-diameter-v1"))
        drivers = (temperature=boxes["temperature_C"], PAR=boxes["reaction_par_uEin_m2_s"])
        step = boxes["step_seconds"]
        indices = tracer_indices(model)
        members = Dict("c05" => :Cocco_1, "c10" => :Diazo_1, "c15" => :Diatom_1)
        @testset "$name" for name in keys(boxes["cases"])
            case = boxes["cases"][name]
            member = members[case["class"]]
            carbon = indices[Symbol(member, :_carbon)]
            pigment = indices[Symbol(member, :_chlorophyll)]
            start = zeros(length(indices))
            start[indices.DIC] = boxes["initial"]["DIC"]
            start[carbon] = boxes["initial"]["carbon"]
            start[pigment] = case["initial_chlorophyll"]
            tendency = similar(start)
            for (pool, concentration) in case["supply"]
                start[indices[Symbol(pool)]] = concentration
            end
            run = ode_problem(model, start, step; auxiliary=drivers)
            run.f(tendency, run.u0, run.p, 0.0)
            production = tendency[carbon]
            @test production ≈ case["production"] rtol = 1e-12
            if member == :Diazo_1
                fixed_nitrogen = production * model.parameters.nitrogen_to_carbon[10]
                @test fixed_nitrogen ≈ case["Nfix"] rtol = 1e-12
            end
            change = step * tendency[pigment]
            @test change ≈ case["chlorophyll"] - case["initial_chlorophyll"] rtol = 1e-12
            # Exclude the separate calcification flux in the Cocco reference.
            @test -tendency[indices.DIC] ≈ case["production"] rtol = 1e-12
            for (pool, uptake) in case["uptake"]
                @test -tendency[indices[Symbol(pool)]] ≈ uptake rtol = 1e-12
            end
        end
    end

    @testset "All 31 phototrophs without grazing or calcification" begin
        box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-phototrophs-v1"))
        drivers = (temperature=box["temperature_C"], PAR=box["reaction_par_uEin_m2_s"])
        step = box["step_seconds"]
        indices = tracer_indices(model)
        carbon = [indices[Symbol(name, :_carbon)] for name in ids[photo]]
        pigment = [indices[Symbol(name, :_chlorophyll)] for name in ids[photo]]
        start = zeros(length(indices))
        start[carbon] .= box["initial_carbon"]
        start[pigment] .= box["initial_chlorophyll"]
        for (pool, concentration) in box["supply"]
            start[indices[Symbol(pool)]] = concentration
        end

        run = ode_problem(model, start, step; auxiliary=drivers)
        tendency = similar(start)
        run.f(tendency, run.u0, run.p, 0.0)
        for i in eachindex(carbon)
            @test tendency[carbon[i]] ≈ box["production"][i] rtol = 1e-12
            change = step * tendency[pigment[i]]
            expected = box["chlorophyll"][i] - start[pigment[i]]
            @test change ≈ expected atol = 8eps(start[pigment[i]]) rtol = 1e-12
        end
        for (pool, uptake) in box["uptake"]
            @test -tendency[indices[Symbol(pool)]] ≈ uptake rtol = 1e-12
        end
        biomass_nitrogen = sum(tendency[carbon] .* classes["R_NC"][photo])
        din = tendency[indices.NH4] + tendency[indices.NO2] + tendency[indices.NO3]
        @test biomass_nitrogen + din ≈ box["Nfix"] rtol = 1e-12
    end
end
