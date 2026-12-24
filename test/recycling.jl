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
