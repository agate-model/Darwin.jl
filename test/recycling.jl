function test_recycling(model)
    box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-recycling-v1"))
    step = box["step_seconds"]
    indices = tracer_indices(model)

    @testset "Background turnover of $name material" for (name, case) in box["cases"]
        initial = zeros(length(indices))
        for (pool, value) in case["initial"]
            initial[indices[Symbol(pool)]] = value
        end
        drivers = (temperature=case["temperature_C"], PAR=box["reaction_par_uEin_m2_s"])
        run = ode_problem(model, initial, step; auxiliary=drivers)
        tendency = similar(initial)
        run.f(tendency, run.u0, run.p, 0.0)

        # The particulate pulse supplies dissolved organics. Only material
        # present at the start of the step can remineralize to inorganic pools.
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
end
