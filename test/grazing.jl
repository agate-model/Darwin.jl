function test_grazing(model, ref, plankton, no_linear_mortality, no_quadratic_mortality)
    (; classes, ids) = plankton
    feeding = ref["feeding"]
    @testset "DarOne food web" begin
        # DarOne stores each prey row by predator. Agate uses consumer rows.
        preferences = interaction_matrix(model, :palatability)
        predators = findall(==(1), classes["ISPRED"])
        @test preferences.rows == ids[predators]
        @test preferences.columns == ids
        @test feeding["predator"] == classes["id"]
        table(field) = [feeding[field][prey][j] for j in predators, prey in classes["id"]]
        expected = table("PALAT")
        @test preferences.matrix == expected
        @test count(!iszero, expected[1:8, :]) == 67

        params = model.parameters
        @test params.dino_maximum_grazing_rate ≈ classes["GRAZEMAX"][24:31] rtol = 1e-12
        @test params.zoo_maximum_grazing_rate ≈ classes["GRAZEMAX"][32:47] rtol = 1e-12
        @test params.grazing_half_saturation == classes["KGRAZESAT"][predators]
        @test params.grazing_q10 ≈ exp.(10 .* classes["GRAZTEMPAE"][predators])
        active = expected .> 0
        @test params.assimilation_efficiency[active] == table("ASSEFF")[active]
        @test all(==(params.grazing_export_fraction), table("EXPORTFRACPREYPRED")[active])
    end

    # These dark boxes isolate feeding with the native product routing.
    settings = (; no_linear_mortality..., no_quadratic_mortality..., acclimation_rate=0.0)
    grazing = Darwin.construct(; parameter_overrides=settings)
    box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-grazing-v1"))
    @testset "Grazing: $name" for (name, case) in box["cases"]
        test_pool_transfer(
            grazing, case, box["step_seconds"], case["reaction_par_uEin_m2_s"]
        )
    end
end
