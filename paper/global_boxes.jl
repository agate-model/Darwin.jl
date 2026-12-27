using Agate.Introspection: interaction_matrix, tracer_indices
using Agate.Runtime: ode_problem
import DarOne
using Darwin
using NCDatasets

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

function box_problem(model)
    temperature = Ref(15.0)
    par = Ref(15.0)
    auxiliary = (temperature=t -> temperature[], PAR=t -> par[])
    problem = ode_problem(model, zeros(101), 10.0 * MODEL_YEAR; auxiliary)
    return (; problem, temperature, par)
end

function box_output(initial)
    return (; first_step=similar(initial), average=similar(initial), final=similar(initial))
end

function julia_boxes!(output, drivers, permutation, input, columns, experiment)
    (; problem, temperature, par) = drivers
    (; steps, interval, periods) = experiment
    state = similar(problem.u0)
    stock = similar(state)
    tendency = similar(state)
    total = similar(state)
    samples = interval * periods
    for j in columns
        temperature[] = input.temperature[j]
        par[] = input.par[j]
        for (i, k) in enumerate(permutation)
            state[k] = input.initial[i, j]
        end
        fill!(total, 0)
        for step in 1:steps
            # MITgcm's positive-frequency TRAC diagnostics sample before the update.
            if step > steps - samples
                total .+= state
            end
            # Darwin3 reads non-negative stocks for rates but advances the signed state.
            stock .= max.(state, 0.0)
            problem.f(tendency, stock, problem.p, (step - 1) * Float64(STEP_SECONDS))
            state .+= STEP_SECONDS .* tendency
            if step == 1
                for (i, k) in enumerate(permutation)
                    output.first_step[i, j] = state[k]
                end
            end
        end
        for (i, k) in enumerate(permutation)
            output.final[i, j] = state[k]
            output.average[i, j] = steps == 1 ? state[k] : total[k] / samples
        end
    end
    return nothing
end

function run_boxes(config, model, mapping, input, batch_size, experiment)
    darone = box_output(input.initial)
    darwin = box_output(input.initial)
    traits = feeding_traits(config, mapping.palatability)
    columns = axes(input.initial, 2)
    # Keep mutable drivers and buffers local to each task. Compile the RHS once.
    warmup = @elapsed julia_boxes!(
        darwin, box_problem(model), mapping.permutation, input, 1:1, box_experiment("all")
    )
    println("Julia setup and first update = $warmup s")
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
    chunk = cld(length(columns), Threads.nthreads())
    batches = Iterators.partition(columns, chunk)
    elapsed = @elapsed Threads.@threads :greedy for batch in batches
        julia_boxes!(
            darwin, box_problem(model), mapping.permutation, input, batch, experiment
        )
    end
    println("Darwin.jl warmed batch integration = $elapsed s")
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
        project = TOML.parsefile(joinpath(@__DIR__, "Project.toml"))
        ds.attrib["Agate"] = project["sources"]["Agate"]["rev"]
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

function box_reference(directory)
    config = joinpath(
        abspath(directory), "darwin3", "verification", DarOne.base_configuration
    )
    metadata = TOML.parsefile(joinpath(directory, "reference.toml"))
    metadata["deltaTClock"] == metadata["deltaTtracer"] == STEP_SECONDS &&
    metadata["nsubtime"] == 1 ||
        error("Rebuild the 15-minute reference with paper/build.jl")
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
