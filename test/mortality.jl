function test_mortality(
    model, plankton, no_linear_mortality, no_quadratic_mortality, no_grazing
)
    (; classes, names, ids, photo) = plankton

    @testset "Mortality and organic products" begin
        parameters = model.parameters
        @test parameters.phototroph_linear_mortality_rate == classes["MORT"][photo]
        @test parameters.heterotroph_linear_mortality_rate == classes["MORT"][.!photo]
        @test parameters.phototroph_minimum_biomass == classes["XMIN"][photo]
        @test parameters.heterotroph_minimum_biomass == classes["XMIN"][.!photo]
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
            # These controls predate the biomass floor, CDOM and nitrification.
            settings = (;
                phototroph_minimum_biomass=0.0,
                cdom_fraction=0.0,
                acclimation_rate=0.0,
                ammonium_oxidation_rate=0.0,
                nitrite_oxidation_rate=0.0,
                no_grazing...,
                control...,
            )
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
end
