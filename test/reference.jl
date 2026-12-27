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

@testset "DarOne trait arrays" begin
    @test trait_values("3*1", 3, Int) == [1, 1, 1]
    @test_throws "Expected 3" trait_values("2*0.0", 3)
    @test_throws "Unexpected repeat" trait_values("4*0.0", 3)
    rows = feeding_rows(Any[0.0, 0.27, "2*0.0"], ["c01", "c02"])
    @test rows["c02"][1] == 0.27
    @test rows["c01"][2] == 0.0
end

function test_reference(model, ref, plankton, picoeuk)
    (; classes, names, ids, photo) = plankton
    feeding = ref["feeding"]
    grid = RectilinearGrid(; size=4, z=(-4, 0), topology=(Flat, Flat, Bounded))
    named = Darwin.construct(:Follett2022; grid)

    @testset "Agate plankton" begin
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

    @testset "Follett2022 sinking speeds" begin
        # run33_5 uses different sinking coefficients from the DarOne box.
        # Compare the downward speed in m day⁻¹ at the open bottom face.
        speed(tracer) = -day * biogeochemical_drift_velocity(named, Val(tracer)).w[1, 1, 1]
        volume = classes["BIOVOL"]
        diameter = cbrt.(6 .* volume[photo] ./ π)
        carbon = speed.(Symbol.(ids[photo], "_carbon"))
        @test all(isapprox.(carbon, 0.05 .* diameter .^ 0.85; rtol=1e-12))
        @test speed.(Symbol.(ids[photo], "_chlorophyll")) == carbon
        @test all(iszero, speed.(ids[names .== "Zoo"]))
        bacteria = names .== "Bact"
        @test speed.(ids[bacteria]) ≈ 0.028 .* volume[bacteria] .^ 0.39 rtol = 1e-12
        @test all(==(10), speed.((:POC, :PON, :POP, :POFe, :POSi)))
        @test speed(:PIC) ≈ 15
        @test iszero(speed(:ALK))
        @test iszero(speed(:FeT))
        @test iszero(biogeochemical_drift_velocity(model, Val(:POC)).w[1, 1, 1])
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
            # Supply oxygen to reproduce the ungated DarOne dissolution rate.
            initial[indices.O2] = 200.0
            initial[indices.POSi] = first(reference["POSi"])
            initial[indices.SiO2] = first(reference["SiO2"])
            auxiliary = (temperature=box["temperature_C"], PAR=0.0)
            problem = ode_problem(model, initial, step; fixed_tracers, auxiliary)
            tendency = similar(problem.u0)
            @ci_time "First tendency ($mode)" problem.f(
                tendency, problem.u0, problem.p, 0.0
            )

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
end
