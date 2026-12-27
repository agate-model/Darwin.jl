function test_phototrophy(model, plankton, picoeuk, growth_overrides)
    (; classes, ids, photo) = plankton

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
        first_step_tracers = (; tracers..., O2=:O2, ALK=:ALK)
        indices = tracer_indices(model)
        initial = zeros(length(indices))
        for (name, tracer) in pairs(first_step_tracers)
            initial[indices[tracer]] = first(picoeuk["state"][string(name)])
        end

        step = only(diff(picoeuk["time_seconds"]))
        problem = ode_problem(model, initial, step; auxiliary)
        tendency = similar(problem.u0)
        problem.f(tendency, problem.u0, problem.p, 0.0)
        for (name, tracer) in pairs(first_step_tracers)
            before, after = picoeuk["state"][string(name)]
            change = step * tendency[indices[tracer]]
            @test change ≈ after - before atol = 8eps(before) rtol = 1e-12
        end
        @test all(
            iszero(tendency[i]) for
            (tracer, i) in pairs(indices) if tracer ∉ values(first_step_tracers)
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
                @test tendency[indices.ALK] ≈ case["uptake"]["NO3"] rtol = 1e-12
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
            for pool in (:DIC, :O2, :ALK, :PIC)
                start[indices[pool]] = boxes["initial"][string(pool)]
            end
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
            dic_uptake = case["production"] + case["calcification"]
            @test -tendency[indices.DIC] ≈ dic_uptake rtol = 1e-12
            @test tendency[indices.ALK] ≈ case["alkalinity"] rtol = 1e-12
            @test tendency[indices.O2] ≈ case["oxygen"] rtol = 1e-12
            @test iszero(tendency[indices.PIC])
            for (pool, uptake) in case["uptake"]
                @test -tendency[indices[Symbol(pool)]] ≈ uptake rtol = 1e-12
            end
        end
    end

    @testset "All 31 phototrophs without grazing or calcification" begin
        box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-phototrophs-v1"))
        # This DarOne run sets a_R_PICPOC(4) to zero.
        without_calcification = Darwin.construct(;
            parameter_overrides=(; growth_overrides..., cocco_calcite_to_organic_carbon=0.0)
        )
        drivers = (temperature=box["temperature_C"], PAR=box["reaction_par_uEin_m2_s"])
        step = box["step_seconds"]
        indices = tracer_indices(without_calcification)
        carbon = [indices[Symbol(name, :_carbon)] for name in ids[photo]]
        pigment = [indices[Symbol(name, :_chlorophyll)] for name in ids[photo]]
        start = zeros(length(indices))
        start[carbon] .= box["initial_carbon"]
        start[pigment] .= box["initial_chlorophyll"]
        for (pool, concentration) in box["supply"]
            start[indices[Symbol(pool)]] = concentration
        end

        run = ode_problem(without_calcification, start, step; auxiliary=drivers)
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
        @test tendency[indices.ALK] ≈ box["uptake"]["NO3"] rtol = 1e-12
        @test tendency[indices.O2] ≈ 170 * box["uptake"]["PO4"] rtol = 1e-12
        biomass_nitrogen = sum(tendency[carbon] .* classes["R_NC"][photo])
        din = tendency[indices.NH4] + tendency[indices.NO2] + tendency[indices.NO3]
        @test biomass_nitrogen + din ≈ box["Nfix"] rtol = 1e-12
    end
end
