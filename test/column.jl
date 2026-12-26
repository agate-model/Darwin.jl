using OceanBioME: Biogeochemistry, PrescribedPhotosyntheticallyActiveRadiation
using Oceananigans: CenterField, HydrostaticFreeSurfaceModel, UpwindBiased, set!, time_step!
using Oceananigans.Models: ExplicitFreeSurface

@testset "Iron budget in a sinking Tricho column" begin
    box = load_fixture(joinpath(@__DIR__, "fixtures", "darone-iron-v2"))
    case = box["cases"]["transition"]
    grid = RectilinearGrid(; size=2, z=[-10, -3, 0], topology=(Flat, Flat, Bounded))
    tricho = Darwin.construct(;
        grid,
        plankton_pfts=(
            Pro=0, Syn=0, PicoEuk=0, Cocco=0, Diazo=0, Diatom=0, Dino=0, Zoo=0, Bact=0
        ),
        parameter_overrides=(zoo_quadratic_mortality_rate=0.0,),
    )
    # Match DarOne at the surface and keep the lower layer cold and dark.
    temperature, PAR = CenterField(grid), CenterField(grid)
    temperature[1, 1, 1] = 10
    temperature[1, 1, 2] = box["temperature_C"]
    PAR[1, 1, 2] = box["reaction_par_uEin_m2_s"]
    light = PrescribedPhotosyntheticallyActiveRadiation((; temperature, PAR))
    model = HydrostaticFreeSurfaceModel(
        grid;
        biogeochemistry=Biogeochemistry(tricho; light_attenuation=light),
        tracer_advection=UpwindBiased(; order=1),
        free_surface=ExplicitFreeSurface(),
    )
    initial = (; (Symbol(name) => value for (name, value) in box["initial"])...)
    set!(model; initial..., FeT=case["FeT"], POC=case["POC"], POFe=1e-5)
    c = model.tracers
    living_iron(k) = (0.004 / 120) * c.Tricho_1_carbon[1, 1, k]
    function inventory(k)
        return c.FeT[1, 1, k] +
               c.DOFe[1, 1, k] +
               c.POFe[1, 1, k] +
               0.001 * c.CDOM[1, 1, k] +
               living_iron(k)
    end
    total_iron() = 7 * inventory(1) + 3 * inventory(2)
    before = total_iron()
    # Both layers start with the same scavenging rate. Only the bottom exports iron.
    speed = 0.05 * only(plankton_diameters(tricho))^0.85 / day
    export_flux = (10 / day) * c.POFe[1, 1, 1] + speed * living_iron(1)
    step = box["step_seconds"]
    time_step!(model, step; euler=true)
    @test c.FeT[1, 1, 2] ≈ case["final_FeT"] rtol = 1e-12
    @test c.FeT[1, 1, 1] ≈ case["FeT"] - step * case["scavenging"] rtol = 1e-12
    loss = step * (10 * case["scavenging"] + export_flux)
    @test before - total_iron() ≈ loss atol = 16eps(before) rtol = 0
end
