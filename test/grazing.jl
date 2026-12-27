function test_grazing(model, ref, plankton, no_linear_mortality, no_quadratic_mortality)
    (; classes, ids) = plankton
    feeding = ref["feeding"]
    # DarOne stores each prey row by predator. Agate uses consumer rows.
    predators = findall(==(1), classes["ISPRED"])
    table(field) = [feeding[field][prey][j] for j in predators, prey in classes["id"]]
    expected = table("PALAT")
    @testset "DarOne food web" begin
        preferences = interaction_matrix(model, :palatability)
        @test preferences.rows == ids[predators]
        @test preferences.columns == ids
        @test feeding["predator"] == classes["id"]
        @test all(isapprox.(preferences.matrix, expected; rtol=1e-12))

        params = model.parameters
        @test params.dino_maximum_grazing_rate ≈ classes["GRAZEMAX"][24:31] rtol = 1e-12
        @test params.zoo_maximum_grazing_rate ≈ classes["GRAZEMAX"][32:47] rtol = 1e-12
        @test params.grazing_half_saturation == classes["KGRAZESAT"][predators]
        @test params.grazing_q10 ≈ exp.(10 .* classes["GRAZTEMPAE"][predators])
        active = expected .> 0
        @test params.assimilation_efficiency[active] == table("ASSEFF")[active]
        @test all(==(params.grazing_export_fraction), table("EXPORTFRACPREYPRED")[active])
    end

    @testset "Custom Zoo sizes" begin
        # Compare diets at identical diameters, including the native size of c47.
        diameters = cbrt.(6 .* classes["BIOVOL"] ./ π)
        sizes = [sqrt(diameters[32] * diameters[33]), diameters[47]]
        custom = Darwin.construct(;
            plankton_pfts=(Zoo=(Zoo=sizes, ZooGeneralist=sizes),),
            parameter_overrides=(zoo_quadratic_mortality_rate=0.0,),
        )
        web = interaction_matrix(custom, :palatability)
        pro = only(findall(==(:Pro_1), web.columns))
        preference(zoo) = web.matrix[only(findall(==(zoo), web.rows)), pro]
        @test preference(:Zoo_1) ≈ 0.3^0.25
        @test iszero(preference(:Zoo_2))
        @test preference(:ZooGeneralist_1) == preference(:ZooGeneralist_2) == 0.1
    end

    # Prescribe PALAT so the one-step checks isolate ingestion and photosynthesis.
    settings = (;
        no_linear_mortality...,
        no_quadratic_mortality...,
        acclimation_rate=0.0,
        cocco_calcite_to_organic_carbon=0.0,
        iron_scavenging_rate=0.0,
    )
    grazing = Darwin.construct(; parameter_overrides=(; settings..., palatability=expected))
    box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-grazing-v1"))
    step = box["step_seconds"]
    @testset "Grazing: $name" for (name, case) in box["cases"]
        test_pool_transfer(grazing, case, step, case["reaction_par_uEin_m2_s"])
    end

    indices = tracer_indices(grazing)
    function initial_state(pools)
        state = zeros(length(indices))
        for (pool, value) in pools
            state[indices[Symbol(pool)]] = value
        end
        return state
    end

    @testset "Calcite release from Cocco" begin
        case = box["cases"]["cocco"]
        auxiliary = (temperature=case["temperature_C"], PAR=case["reaction_par_uEin_m2_s"])
        # DarOne c05 with stock mortality and R_PICPOC, without and with grazing by c36.
        for (zoo, expected_pic) in ((0.0, 0.007776), (0.4, 0.01719698611408256))
            state = initial_state(case["initial"])
            state[indices.Zoo_5] = zoo
            run = ode_problem(model, state, step; auxiliary)
            tendency = similar(state)
            run.f(tendency, state, run.p, 0.0)
            lost_carbon = -step * tendency[indices.Cocco_1_carbon]
            @test step * tendency[indices.PIC] ≈ expected_pic rtol = 1e-12
            @test expected_pic ≈ classes["R_PICPOC"][5] * lost_carbon rtol = 1e-12
            @test iszero(tendency[indices.DIC])
            @test iszero(tendency[indices.ALK])
        end
    end

    # Compare both carbon sources directly. Only photosynthesis synthesizes pigment.
    dino = box["dino"]
    production = biogeochemical_diagnostics(grazing, NPP; tracer=:Dino_1_carbon)
    gain = biogeochemical_diagnostics(grazing, GrazingGain; tracer=:Dino_1_carbon)
    @testset "Minimum palatable biomass" begin
        # Dino_1 weights Bact_1 by 0.3. Only the second case exceeds phygrazmin.
        state = initial_state(dino["initial"])
        auxiliary = (temperature=dino["temperature_C"], PAR=0.0)
        phygrazmin = 1.2e-8
        state[indices.Bact_1] = 2 * phygrazmin
        @test iszero(only(gain(grazing, state; auxiliary)))
        state[indices.Bact_1] = 5 * phygrazmin
        @test only(gain(grazing, state; auxiliary)) > 0
    end
    @testset "Dino mixotrophy: $name" for (name, case) in dino["cases"]
        state = initial_state(dino["initial"])
        state[indices.Bact_2] = case["initial_prey"]
        auxiliary = (temperature=dino["temperature_C"], PAR=case["reaction_par_uEin_m2_s"])
        @test only(production(grazing, state; auxiliary)) ≈ case["PP0024"] rtol = 1e-12
        @test only(gain(grazing, state; auxiliary)) ≈ case["GrGn0024"] rtol = 1e-12

        run = ode_problem(grazing, state, step; auxiliary)
        tendency = similar(state)
        run.f(tendency, state, run.p, 0.0)
        for tracer in (:Dino_1_carbon, :Dino_1_chlorophyll, :Bact_2)
            i = indices[tracer]
            @test state[i] + step * tendency[i] ≈ case[string(tracer)] rtol = 1e-12
        end
    end

    @testset "One day of mixed feeding and recycling" begin
        generated = Darwin.construct(; parameter_overrides=settings)
        start = box["cases"]["picoeuk_rich"]
        history = box["history"]
        state = initial_state(start["initial"])
        state[indices.O2] = 200.0
        auxiliary = (
            temperature=start["temperature_C"], PAR=start["reaction_par_uEin_m2_s"]
        )
        run = ode_problem(generated, state, history["steps"] * step; auxiliary)
        tendency = similar(state)
        for n in 1:history["steps"]
            run.f(tendency, state, run.p, (n - 1) * step)
            state .+= step .* tendency
        end
        for (pool, value) in history["final"]
            @test state[indices[Symbol(pool)]] ≈ value rtol = 1e-12
        end
    end
end
