import Agate
using Agate.Introspection: interaction_matrix, tracer_indices
using Agate.Runtime: ode_problem
import DarOne
using Darwin
using NCDatasets
using OrdinaryDiffEqLowOrderRK: Euler
import Pkg
using SciMLBase:
    ODEProblem,
    EnsembleProblem,
    EnsembleThreads,
    EnsembleSerial,
    DiscreteCallback,
    solve,
    successful_retcode,
    derivative_discontinuity!

include(joinpath(@__DIR__, "..", "validation", "darone", "fixtures.jl"))
include("darone.jl")

function box_experiment(mode)
    year = MODEL_YEAR ÷ STEP_SECONDS
    if mode == "pilot"
        month = year ÷ 12
        return (; steps=month, interval=month, periods=1, window="30-day pilot mean")
    elseif mode == "all"
        return (; steps=1, interval=1, periods=1, window="After one 15-minute step")
    elseif mode == "ten-year"
        return (;
            steps=10 * year, interval=year, periods=2, window="Mean of years 9 and 10"
        )
    end
    return error("Expected pilot, all or ten-year")
end

function surface_boxes()
    data = pkgdir(DarOne, "data", "darwin")
    # Read the stored values directly so land zeros remain distinct from invalid wet cells.
    temperature = NCDataset(joinpath(data, "surface_temperature.nc")) do ds
        return Float64.(Array(variable(ds, "Ttave"))[:, :, 1, 1])
    end
    state = NCDataset(joinpath(data, "surface_tracers.nc")) do ds
        stocks = Matrix{Float64}(undef, 101, length(temperature))
        for i in 1:70
            stocks[i, :] = vec(Array(variable(ds, tracer_field(i)))[:, :, 1, 1])
        end
        # The seed files lack pigments. Supply 0.09 mg Chl per mmol C in both models.
        stocks[71:101, :] .= 0.09 .* stocks[21:51, :]
        return stocks
    end

    # DarOne's third light level, integrated as a prescribed scalar in μmol photons m⁻² s⁻¹.
    # Wavelengths from data.radtrans and conversion from radtrans_init_fixed.F.
    par = NCDataset(joinpath(data, "par_upper4.nc")) do ds
        photons = zeros(size(temperature))
        for (i, wavelength) in enumerate(400:25:700)
            scale = wavelength * 1e-3 / (6.6256e-34 * 2.998e8 * 6.023e23)
            for prefix in ("Ed", "Es")
                band = Array(variable(ds, prefix * lpad(i, 3, '0')))[:, :, 3, 1]
                photons .+= scale .* band
            end
        end
        return photons
    end
    all(isfinite, state) && all(isfinite, temperature) && all(isfinite, par) ||
        error("Non-finite DarOne input")
    wet = findall(>(0), state[1, :])
    cells = filter(i -> all(>=(0), view(state, :, i)), wet)
    # Apply the same mask as the full community before removing the five N fixers.
    # No Diazo or Tricho biomass means no fixation in either closed box.
    state[30:34, :] .= 0
    state[80:84, :] .= 0
    minimum(par[cells]) >= 0 || error("Negative PAR")
    println(
        "Wet cells = $(length(wet)), excluded negative stocks = $(length(wet)-length(cells))",
    )
    return (; state, temperature, par, cells)
end

function box_mapping(model, metadata)
    # Native order is 20 pools, 50 carbon biomasses, then 31 pigments.
    pools = sort(
        collect(keys(metadata["tracers"])); by=k -> metadata["tracers"][k]["index"]
    )
    ref = load_fixture()
    ref["sources"] == metadata["sources"] || error("DarOne revisions differ")
    classes = ref["classes"]
    names = ref["groups"]["GRP_NAMES"][classes["GROUP"]]
    ids = Symbol.(names, "_", classes["IGROUP"])
    replace!(ids, :Zoo_16 => :ZooGeneralist_1)
    photo = ids[classes["ISPHOTO"] .== 1]
    tracers = vcat(
        Symbol.(pools[1:20]),
        Symbol.(photo, "_carbon"),
        ids[32:end],
        Symbol.(photo, "_chlorophyll"),
    )

    indices = tracer_indices(model)
    permutation = [indices[name] for name in tracers]
    sort(permutation) == 1:length(indices) || error("Tracer mapping is not one-to-one")

    consumers = findall(==(1), classes["ISPRED"])
    web = interaction_matrix(model, :palatability)
    web.rows == ids[consumers] && web.columns == ids || error("Unexpected feeding order")
    palatability = zeros(length(ids), length(ids))
    palatability[:, consumers] .= transpose(web.matrix)
    original = [ref["feeding"]["PALAT"][prey][j] for j in consumers, prey in classes["id"]]
    return (; tracers, permutation, palatability, generated=web.matrix, original)
end

function box_problem(model, stop)
    temperature = Ref(15.0)
    par = Ref(15.0)
    auxiliary = (temperature=t -> temperature[], PAR=t -> par[])
    problem = ode_problem(model, zeros(101), stop; auxiliary)
    return (; problem, temperature, par)
end

function box_output(initial)
    return (; first_step=similar(initial), average=similar(initial), final=similar(initial))
end

function box_batches(model, permutation, input, experiment, workers)
    # Each ensemble member advances independent columns using the same fixed clock.
    stop = Float64(experiment.steps * STEP_SECONDS)
    samples = experiment.interval * experiment.periods
    start = stop - samples * STEP_SECONDS
    order = invperm(permutation)
    function observe!(integrator)
        # MITgcm averages the state before each update.
        integrator.p.total .+= integrator.uprev
        return derivative_discontinuity!(integrator, false)
    end
    callback = DiscreteCallback(
        (u, t, integrator) -> t > start, observe!; save_positions=(false, false)
    )
    return map(1:min(workers, length(input.cells))) do i
        columns = i:workers:length(input.cells)
        initial = input.initial[order, columns]
        (; problem, temperature, par) = box_problem(model, stop)
        stock = similar(problem.u0)
        tendency = similar(stock)
        function rates!(du, u, p, t)
            for (k, j) in enumerate(columns)
                temperature[] = input.temperature[j]
                par[] = input.par[j]
                # Only rate inputs are clipped. The state remains signed.
                @views stock .= max.(u[:, k], 0.0)
                problem.f(tendency, stock, problem.p, t)
                @views du[:, k] .= tendency
            end
            return nothing
        end
        p = (; columns, total=zero(initial), samples)
        return ODEProblem(rates!, initial, (0.0, stop), p; callback)
    end
end

function solve_batches!(output, problems, permutation)
    function initialize_batch(_, ctx)
        problem = problems[ctx.sim_id]
        fill!(problem.p.total, 0.0)
        return problem
    end
    # Each problem owns its state, forcing and diagnostic buffers.
    ensemble = EnsembleProblem(
        first(problems); prob_func=initialize_batch, safetycopy=false
    )
    backend = length(problems) == 1 ? EnsembleSerial() : EnsembleThreads()
    solutions = solve(
        ensemble,
        Euler(),
        backend;
        trajectories=length(problems),
        dt=Float64(STEP_SECONDS),
        adaptive=false,
        save_everystep=false,
        save_start=false,
        saveat=[Float64(STEP_SECONDS)],
        save_end=true,
        dense=false,
    )
    for sol in solutions.u
        successful_retcode(sol) || error("Box integration failed: $(sol.retcode)")
        (; columns, total, samples) = sol.prob.p
        @views output.first_step[:, columns] .= sol.u[1][permutation, :]
        @views output.final[:, columns] .= sol.u[end][permutation, :]
        if sol.t[end] == STEP_SECONDS
            @views output.average[:, columns] .= output.first_step[:, columns]
        else
            @views output.average[:, columns] .= total[permutation, :] ./ samples
        end
    end
    return nothing
end

function run_boxes(config, model, mapping, input, batch_size, experiment)
    darone = box_output(input.initial)
    darwin = box_output(input.initial)
    traits = feeding_traits(config, mapping.palatability)
    columns = axes(input.initial, 2)
    setup = @elapsed problems = box_batches(
        model, mapping.permutation, input, experiment, Threads.nthreads()
    )
    println("Julia batch setup = $setup s")
    integration = @elapsed solve_batches!(darwin, problems, mapping.permutation)
    println("Darwin.jl integration including first solve compilation = $integration s")
    tiles = Iterators.partition(columns, batch_size)
    elapsed = @elapsed Threads.@threads :greedy for batch in tiles
        selected = vcat(batch, fill(last(batch), batch_size - length(batch)))
        result = native_boxes(
            config,
            traits,
            mapping.palatability,
            input.initial[:, selected],
            input.temperature[selected],
            input.par[selected],
            experiment,
        )
        for key in keys(darone)
            @views darone[key][:, batch] .= result[key][:, 1:length(batch)]
        end
    end
    println("DarOne batches including process launch, I/O and checks = $elapsed s")
    return (; darone, darwin)
end

# All remaining classes have the same fixed Fe:C ratio. CDOM carries Fe with P.
function iron_inventory(x)
    return x[6] + x[11] + x[15] + 0.001 * x[20] + (0.001 / 120) * sum(@view x[21:70])
end

function check_boxes(results, input, names)
    (; initial, cells) = input
    before = iron_inventory.(eachcol(initial))
    for (name, output) in pairs(results)
        for state in output
            all(isfinite, state) || error("Non-finite $name result")
            all(iszero, view(state, 30:34, :)) && all(iszero, view(state, 80:84, :)) ||
                error("Unexpected $name diazotrophs")
        end
        negative = count(column -> any(<(0), column), eachcol(output.final))
        after = iron_inventory.(eachcol(output.final))
        drift = maximum(abs.(after .- before) ./ max.(before, eps()))
        println(
            "$name final stocks: $negative boxes with negatives, maximum relative Fe drift = $drift",
        )
        drift <= 1e-9 || error("Iron budget failed for $name")
    end

    # Apply the local accuracy test to the first step only. Compensating gains
    # and losses can make a relative error in the net change ill-conditioned.
    reference = results.darone.first_step
    residual = abs.(results.darwin.first_step .- reference)
    scale = max.(initial, abs.(reference .- initial))
    scaled = ifelse.(iszero.(residual), 0.0, residual ./ scale)
    worst, index = findmax(scaled)
    println(
        "Maximum scaled first-step error = $worst for $(names[index[1]]) at cell $(cells[index[2]])",
    )
    worst <= 1e-12 || error("First-step error exceeds 1e-12")

    chl(x) = vec(sum(view(x, 71:101, :); dims=1))
    native = chl(results.darone.average)
    difference = chl(results.darwin.average) .- native
    println(
        "Maximum absolute total chlorophyll difference = $(maximum(abs, difference)) mg Chl m⁻³",
    )
    positive = native .> 0
    if any(positive)
        percent = 100 .* difference[positive] ./ native[positive]
        println(
            "Signed chlorophyll difference (%) over $(length(percent)) positive references = $(extrema(percent))",
        )
    end
end

function save_boxes(path, input, mapping, results, metadata, experiment)
    NCDataset(path, "c") do ds
        ds.attrib["window"] = experiment.window
        ds.attrib["steps"] = experiment.steps
        ds.attrib["step_seconds"] = STEP_SECONDS
        ds.attrib["configuration"] = "Follett2022, no diazotrophs, no iron scavenging, prescribed PAR and temperature"
        for (key, value) in metadata["sources"]
            ds.attrib[key] = value
        end
        ds.attrib["Agate"] = metadata["Agate"]
        defVar(
            ds,
            "cell",
            Int32.(input.cells),
            ("cell",);
            attrib=Dict(
                "long_name" => "1-based linear index into the DarOne 360 by 160 surface grid",
            ),
        )
        defVar(
            ds,
            "temperature",
            input.temperature,
            ("cell",);
            attrib=Dict("units" => "degree_Celsius"),
        )
        defVar(
            ds, "par", input.par, ("cell",); attrib=Dict("units" => "umol photons m-2 s-1")
        )
        defVar(ds, "tracer", string.(mapping.tracers), ("tracer",))
        defVar(ds, "initial", input.initial, ("tracer", "cell"))
        for (name, output) in pairs(results)
            defVar(ds, String(name), output.average, ("tracer", "cell"))
        end
        defVar(ds, "palatability", mapping.generated, ("consumer", "prey"))
        return defVar(ds, "original_palatability", mapping.original, ("consumer", "prey"))
    end
    return println("Saved $path")
end

function box_input(batch_size, pilot, surface=surface_boxes())
    (; state, temperature, par, cells) = surface
    if pilot
        # One deterministic midpoint per equal-count temperature stratum.
        ordered = sort(cells; by=i -> temperature[i])
        cells = ordered[ceil.(Int, ((1:batch_size) .- 0.5) .* length(cells) ./ batch_size)]
    end
    return (;
        initial=state[:, cells], temperature=temperature[cells], par=par[cells], cells
    )
end

# Record the resolved source before running, including local backend experiments.
function agate_revision()
    info = Pkg.dependencies()[Base.PkgId(Agate).uuid]
    samefile(info.source, pkgdir(Agate)) ||
        error("Loaded Agate differs from the active manifest")
    if info.is_tracking_path
        files = String[]
        for folder in ("src", "ext")
            root = pkgdir(Agate, folder)
            isdir(root) || continue
            for (dir, _, names) in walkdir(root), name in names
                endswith(name, ".jl") && push!(files, joinpath(dir, name))
            end
        end
        return "local-src-sha256:" * bytes2hex(SHA.sha256(join(file_hash.(sort!(files)))))
    end
    # Pkg may report the requested revision even when the manifest resolves another tree.
    return "git-tree-sha1:" * info.tree_hash
end

function box_reference(directory)
    config = joinpath(
        abspath(directory), "darwin3", "verification", DarOne.base_configuration
    )
    metadata = TOML.parsefile(joinpath(directory, "reference.toml"))
    metadata["deltaTClock"] == metadata["deltaTtracer"] == STEP_SECONDS &&
    metadata["nsubtime"] == 1 ||
        error("Rebuild the 15-minute reference with paper/build.jl")
    metadata["Agate"] = agate_revision()
    return config, metadata
end

function box_model()
    return Darwin.construct(:Follett2022; parameter_overrides=(; iron_scavenging_rate=0.0))
end

function compare_boxes(directory, mode, path)
    experiment = box_experiment(mode)
    ispath(path) && error("Choose a new results file, $path already exists")
    isdir(dirname(abspath(path))) || error("Missing output directory for $path")
    config, metadata = box_reference(directory)
    batch_size = metadata["batch_size"]
    input = box_input(batch_size, mode == "pilot")
    println(
        "$(length(input.cells)) boxes, $(experiment.window), $(Threads.nthreads()) threads"
    )
    build = @elapsed model = box_model()
    println("Darwin.jl construction = $build s")
    mapping = box_mapping(model, metadata)
    results = run_boxes(config, model, mapping, input, batch_size, experiment)
    check_boxes(results, input, mapping.tracers)
    save_boxes(path, input, mapping, results, metadata, experiment)
    peak = round(Sys.maxrss() / 2^20; digits=1)
    return println(
        "Julia peak RSS including compilation (excluding DarOne processes) = $peak MiB"
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    1 <= length(ARGS) <= 3 || error(
        "Usage: julia --project=paper paper/global_boxes.jl DIRECTORY [pilot|all|ten-year] [RESULTS.nc]",
    )
    mode = get(ARGS, 2, "pilot")
    compare_boxes(first(ARGS), mode, get(ARGS, 3, joinpath(first(ARGS), "$mode.nc")))
end
