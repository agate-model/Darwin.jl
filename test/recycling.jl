function test_recycling(model)
    # The original oxic turnover controls set fracCDOM to zero.
    without_cdom = Darwin.construct(; parameter_overrides=(cdom_fraction=0.0,))
    box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-recycling-v1"))
    @testset "Background turnover of $name material" for (name, case) in box["cases"]
        test_pool_transfer(
            without_cdom, case, box["step_seconds"], box["reaction_par_uEin_m2_s"]
        )
    end

    for (label, fixture) in
        (("Nitrification", "darone-nitrification-v1"), ("CDOM", "darone-cdom-v1"))
        reference = load_fixture(joinpath(@__DIR__, "fixtures", fixture))
        @testset "$label: $name" for (name, case) in reference["cases"]
            test_pool_transfer(
                model, case, reference["step_seconds"], case["reaction_par_uEin_m2_s"]
            )
        end
    end
end

function test_bacteria(model)
    box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-bacteria-v1"))
    @testset "Bacterial growth: $name" for (name, case) in box["cases"]
        test_pool_transfer(model, case, box["step_seconds"], box["reaction_par_uEin_m2_s"])
    end
end

function test_microbial_loop(model)
    history = load_fixture(joinpath(@__DIR__, "fixtures", "darone-microbial-loop-v1"))
    indices = tracer_indices(model)
    state = zeros(length(indices))
    for (name, value) in history["initial"]
        state[indices[Symbol(name)]] = value
    end

    # Replay DarOne's local light. Only oxygen is held fixed in this community.
    step = history["step_seconds"]
    par = history["reaction_par_uEin_m2_s"]
    auxiliary = (temperature=history["temperature_C"], PAR=t -> par[1 + Int(t / step)])
    run = ode_problem(model, state, length(par) * step; auxiliary)
    tendency = similar(state)
    checkpoints = history["checkpoint_steps"]
    @testset "Microbial loop at step $n" for (j, n) in enumerate(checkpoints)
        previous = j == 1 ? 0 : checkpoints[j - 1]
        for i in previous:(n - 1)
            run.f(tendency, state, run.p, i * step)
            state .+= step .* tendency
        end
        for (name, concentrations) in history["state"]
            @test state[indices[Symbol(name)]] ≈ concentrations[j] rtol = 1e-12
        end
    end
end

function test_iron(model)
    box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-iron-v1"))
    indices = tracer_indices(model)
    state = zeros(length(indices))
    for (name, value) in box["initial"]
        state[indices[Symbol(name)]] = value
    end
    auxiliary = (temperature=box["temperature_C"], PAR=box["reaction_par_uEin_m2_s"])
    fluxes = biogeochemical_diagnostics(
        model, (:diazotroph_growth, :dofe_remineralization, :iron_scavenging); tracer=:FeT
    )
    step = box["step_seconds"]
    run = ode_problem(model, state, step; auxiliary)
    tendency = similar(state)

    @testset "Dissolved iron budget: $name" for (name, case) in box["cases"]
        # Tricho sees total dissolved iron after DarOne's first free-iron cap.
        state[indices.FeT] = case["reaction_FeT"]
        state[indices.POC] = case["POC"]
        state[indices.DOFe] = case["DOFe"]
        growth, regeneration, scavenging = fluxes(model, state; auxiliary)
        @test -growth ≈ case["uptake"] rtol = 1e-12
        @test regeneration ≈ case["regeneration"] rtol = 1e-12
        # DarOne loses precision when subtracting bound Fe in the depleted case.
        @test -scavenging ≈ case["scavenging"] rtol = 5e-12

        run.f(tendency, state, run.p, 0.0)
        change = case["before_final_cap"] - state[indices.FeT]
        @test step * tendency[indices.FeT] ≈ change atol = 8eps(state[indices.FeT]) rtol =
            1e-12
    end
end

function test_pool_transfer(model, case, step, par)
    indices = tracer_indices(model)
    initial = zeros(length(indices))
    for (pool, value) in case["initial"]
        initial[indices[Symbol(pool)]] = value
    end
    drivers = (temperature=case["temperature_C"], PAR=par)
    run = ode_problem(model, initial, step; auxiliary=drivers)
    tendency = similar(initial)
    run.f(tendency, run.u0, run.p, 0.0)

    # Both stages use the initial pools. Newly produced dissolved organics
    # and nitrite cannot be consumed until the next explicit step.
    for (pool, value) in case["final"]
        i = indices[Symbol(pool)]
        change = value - initial[i]
        @test step * tendency[i] ≈ change atol = 8eps(initial[i]) rtol = 1e-12
    end
    @test all(
        iszero(tendency[i]) for
        (pool, i) in pairs(indices) if !haskey(case["final"], string(pool))
    )
end
