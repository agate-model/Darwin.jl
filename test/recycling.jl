function test_recycling(model)
    # The original oxic turnover controls set fracCDOM to zero.
    without_cdom = Darwin.construct(; parameter_overrides=(cdom_fraction=0.0,))
    box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-recycling-v1"))
    # Oxygen from the same dissolved-pool experiment with O2 cycling enabled.
    box["cases"]["dissolved"]["final"]["O2"] = 199.9952607274507
    @testset "Background turnover of $name material" for (name, case) in box["cases"]
        test_pool_transfer(
            without_cdom, case, box["step_seconds"], box["reaction_par_uEin_m2_s"]
        )
    end

    for (label, fixture) in (
        ("Nitrification", "darone-nitrification-v1"),
        ("CDOM", "darone-cdom-v1"),
        ("Free calcite", "darone-calcite-v1"),
    )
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
    # DarOne O2 snapshots after one step with both bacterial and background demand.
    final_oxygen = Dict(
        "mixed" => 199.9553934452952,
        "DOC" => 199.94779627178642,
        "DON" => 199.94779627178642,
        "DOP" => 199.9733743872575,
        "DOFe" => 199.94779627178642,
    )
    # Replay the low-oxygen cases separately with denitrification enabled.
    @testset "Bacterial growth: $name" for (name, oxygen) in final_oxygen
        case = box["cases"][name]
        case["final"]["O2"] = oxygen
        test_pool_transfer(model, case, box["step_seconds"], box["reaction_par_uEin_m2_s"])
    end

    # Oxygen consumption starts strictly above the threshold.
    threshold_cases = ((6.0, 6.0), (6.0001, 5.955493445295188))
    @testset "Oxygen threshold at $oxygen" for (oxygen, after) in threshold_cases
        case = box["cases"]["mixed"]
        case["initial"]["O2"] = oxygen
        case["final"]["O2"] = after
        test_pool_transfer(model, case, box["step_seconds"], box["reaction_par_uEin_m2_s"])
    end
end

function test_denitrification(model, plankton)
    box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-denitrification-v1"))
    step = box["step_seconds"]
    @testset "Denitrification: $name" for (name, case) in box["cases"]
        test_pool_transfer(model, case, step, case["reaction_par_uEin_m2_s"])
    end

    @testset "Suboxic community budgets" begin
        # Combine the bacterial box with all phototrophs. Grazing, mortality
        # and scavenging are off, so living carbon changes are retained growth.
        (; classes, names, ids, photo) = plankton
        algae = load_fixture(joinpath(@__DIR__, "fixtures", "darone-phototrophs-v1"))
        initial = box["cases"]["nitrate_threshold"]["initial"]
        indices = tracer_indices(model)
        state = zeros(length(indices))
        for (pool, value) in merge(initial, algae["supply"])
            state[indices[Symbol(pool)]] = value
        end
        carbon = [indices[photo[i] ? Symbol(id, :_carbon) : id] for (i, id) in pairs(ids)]
        pigment = [indices[Symbol(id, :_chlorophyll)] for id in ids[photo]]
        state[carbon[photo]] .= algae["initial_carbon"]
        state[pigment] .= algae["initial_chlorophyll"]
        auxiliary = (temperature=20.0, PAR=algae["reaction_par_uEin_m2_s"])
        run = ode_problem(model, state, step; auxiliary)
        change = similar(state)
        run.f(change, state, run.p, 0.0)
        change .*= step

        pools(keys...) = sum(change[indices[key]] for key in keys)
        biomass(ratio) = sum(classes[ratio] .* change[carbon])
        cdom = change[indices.CDOM]
        calcite = change[indices.PIC] + biomass("R_PICPOC")
        organic = pools(:DOC, :POC) + 120 * cdom + sum(change[carbon])
        @test change[indices.DIC] + calcite + organic ≈ 0 atol = 1e-14
        @test pools(:PO4, :DOP, :POP) + cdom + biomass("R_PC") ≈ 0 atol = 1e-15
        @test pools(:FeT, :DOFe, :POFe) + 0.001 * cdom + biomass("R_FEC") ≈ 0 atol = 1e-18
        @test pools(:SiO2, :POSi) + biomass("R_SIC") ≈ 0 atol = 1e-15
        @test pools(:ALK, :NO3) + 2 * calcite ≈ 0 atol = 1e-14

        # Only photosynthesis changes oxygen below the respiration threshold.
        uptake = sum(classes["R_PC"][photo] .* change[carbon[photo]])
        @test change[indices.O2] ≈ 170 * uptake rtol = 1e-12

        # Background DON and DOP need not have the bacterial N:P ratio.
        fixers = (names .== "Diazo") .| (names .== "Tricho")
        fixed = sum(change[carbon[fixers]] .* classes["R_NC"][fixers])
        respired = (1 / 0.14 - 1) * sum(change[carbon[names .== "Bact"]])
        background = step * 5e-8 * (initial["DON"] + 104 * initial["DOP"])
        lost = background + respired * (16 + 104) / 120
        nitrogen = pools(:NO3, :NO2, :NH4, :DON, :PON) + 16 * cdom + biomass("R_NC")
        @test nitrogen ≈ fixed - lost rtol = 1e-12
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
    run = ode_problem(model, state, length(par) * step; auxiliary, fixed_tracers=(:O2,))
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
    box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-iron-v2"))
    indices = tracer_indices(model)
    initial = zeros(length(indices))
    for (name, value) in box["initial"]
        initial[indices[Symbol(name)]] = value
    end
    auxiliary = (temperature=box["temperature_C"], PAR=box["reaction_par_uEin_m2_s"])
    fluxes = biogeochemical_diagnostics(
        model, (:diazotroph_growth, :dofe_remineralization, :iron_scavenging); tracer=:FeT
    )
    step = box["step_seconds"]
    tendency = similar(initial)

    @testset "Dissolved iron budget: $name" for (name, case) in box["cases"]
        state = copy(initial)
        state[indices.FeT] = case["FeT"]
        state[indices.POC] = case["POC"]
        state[indices.DOFe] = case["DOFe"]
        run = ode_problem(model, state, step; auxiliary)
        growth, regeneration, scavenging = fluxes(model, state; auxiliary)
        @test -growth ≈ case["uptake"] rtol = 1e-12
        @test regeneration ≈ case["regeneration"] rtol = 1e-12
        # DarOne loses precision when subtracting bound Fe in the depleted case.
        @test -scavenging ≈ case["scavenging"] rtol = 5e-12

        run.f(tendency, run.u0, run.p, 0.0)
        change = case["final_FeT"] - case["FeT"]
        @test step * tendency[indices.FeT] ≈ change atol = 8eps(case["FeT"]) rtol = 1e-12
    end
end

function test_pool_transfer(model, case, step, par)
    indices = tracer_indices(model)
    initial = zeros(length(indices))
    # Earlier oxic fixtures record this background only in their provenance.
    initial[indices.O2] = 200.0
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
    # Earlier turnover controls omit ALK. Only nitrate production changes it.
    if !haskey(case["final"], "ALK")
        @test tendency[indices.ALK] == -tendency[indices.NO3]
    end
    @test all(
        iszero(tendency[i]) for
        (pool, i) in pairs(indices) if pool != :ALK && !haskey(case["final"], string(pool))
    )
end
