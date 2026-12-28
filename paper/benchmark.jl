# Run from a fresh Julia process. The reference executable is built separately.
const load_start = time_ns()
using BenchmarkTools
using Random
using Statistics
include("global_boxes.jl")
const load_seconds = (time_ns() - load_start) / 1e9

# MITgcm records wall time summed over all steps in each section. The biology
# section is nested in the main loop and includes the native light and Fe routines.
function native_timers(path)
    log = read(path, String)
    function seconds(section)
        marker = findlast("Seconds in section \"$section ", log)
        isnothing(marker) && error("Missing MITgcm timer for $section")
        value = match(r"Wall clock time:\s*(\S+)", log, last(marker))
        isnothing(value) && error("Missing wall time for $section")
        return parse(Float64, only(value.captures))
    end
    return (; loop=seconds("MAIN_DO_LOOP"), biology=seconds("DARWIN_FORCING"))
end

function report_memory()
    if Sys.islinux() && isfile("/proc/self/status")
        rss = match(r"VmRSS:\s*(\d+) kB", read("/proc/self/status", String))
        isnothing(rss) ||
            println("Julia resident memory after trials = $(parse(Int, rss[1]) / 1024) MiB")
    end
    return println(
        "Julia peak RSS including compilation, excluding DarOne children = $(Sys.maxrss() / 2^20) MiB",
    )
end

# Record compilation inside the timed solve, excluding the benchmark harness.
function timed_solve!(output, problems, permutation, compiled)
    stats = @timed solve_batches!(output, problems, permutation)
    return compiled[] = stats.compile_time
end

function measure_pair(reference, model, permutation, input, experiment, julia_first)
    (; config, traits, palatability) = reference
    (; initial, temperature, par) = input
    darwin = box_output(initial)
    setup = @elapsed problems = box_batches(model, permutation, input, experiment, 1)
    compiled = Ref(0.0)
    bench = @benchmarkable timed_solve!($darwin, $problems, $permutation, $compiled) evals =
        1 samples = 1
    # The caller warms this exact path once. Each measured pair advances each model once.
    timers = Ref((; loop=0.0, biology=0.0))
    if julia_first
        trial = run(bench; warmup=false)
    end
    wall = @elapsed darone = native_boxes(
        config,
        traits,
        palatability,
        initial,
        temperature,
        par,
        experiment;
        inspect_log=path -> (timers[] = native_timers(path)),
    )
    if !julia_first
        trial = run(bench; warmup=false)
    end
    times = (;
        darwin=time(trial) / 1e9,
        timers[]...,
        wall,
        setup,
        compile=compiled[],
        gc=gctime(trial) / 1e9,
        bytes=memory(trial),
        allocations=allocs(trial),
    )
    return (; darone, darwin), times
end

# Central distribution-free interval for the median of independent paired sweeps.
# For 12 sweeps the third and tenth order statistics give 96.14% coverage.
function median_interval(ratios)
    n = length(ratios)
    n < 6 && return nothing
    ordered = sort(ratios)
    # At most 2.5% in either tail of Binomial(n, 1/2).
    limit = big(2)^n ÷ 40
    tail = zero(BigInt)
    for k in 1:n
        tail += binomial(big(n), k - 1)
        if tail > limit
            return (ordered[k - 1], ordered[n - k + 2])
        end
    end
end

function tile_input(input, columns, width)
    # Repeat from the start of the final partial tile in both implementations.
    selected = columns[mod1.(1:width, length(columns))]
    return (;
        initial=input.initial[:, selected],
        temperature=input.temperature[selected],
        par=input.par[selected],
        cells=input.cells[selected],
    )
end

function benchmark_sweeps(ds, reference, model, mapping, input, experiment, samples)
    (; batch_size) = reference
    tiles = collect(Iterators.partition(eachindex(input.cells), batch_size))
    batches = length(tiles)
    println(
        "$(length(input.cells)) cells, $batches batches × $batch_size boxes × $(experiment.steps) steps",
    )
    warm = tile_input(input, first(tiles), batch_size)
    pair, timings = measure_pair(
        reference, model, mapping.permutation, warm, experiment, true
    )
    check_boxes(pair, warm, mapping.tracers)
    println("Full batch warm-up complete. Paired sweeps to run = $samples.")
    flush(stdout)
    results = (; darone=box_output(input.initial), darwin=box_output(input.initial))
    seed = 20261228
    rng = Xoshiro(seed)
    ds.attrib["seed"] = seed
    ds.attrib["batch_size"] = batch_size
    ds.attrib["steps"] = experiment.steps
    ds.attrib["step_seconds"] = STEP_SECONDS
    defVar(ds, "cell", Int32.(input.cells), ("cell",))
    defVar(ds, "temperature", input.temperature, ("cell",))
    defDim(ds, "batch", batches)
    defDim(ds, "sweep", samples)
    for name in keys(timings)
        units = name in (:bytes, :allocations) ? String(name) : "s"
        defVar(ds, String(name), Float64, ("batch", "sweep"); attrib=Dict("units" => units))
    end
    for name in ("position", "darwin_first")
        defVar(ds, name, Int32, ("batch", "sweep"))
    end

    ratios = Float64[]
    darwin_first = isodd.(1:batches)
    for sweep in 1:samples
        # Reverse each batch's order on the next sweep, and randomise batch traversal.
        if isodd(sweep)
            shuffle!(rng, darwin_first)
        else
            darwin_first .= .!darwin_first
        end
        order = randperm(rng, batches)
        times = map(_ -> zeros(batches), timings)
        for i in order
            columns = tiles[i]
            batch = tile_input(input, columns, batch_size)
            outputs, sample = measure_pair(
                reference, model, mapping.permutation, batch, experiment, darwin_first[i]
            )
            for key in keys(times)
                times[key][i] = sample[key]
            end
            # Padding costs time but contributes no additional validation cells.
            for name in keys(results), key in keys(outputs[name])
                @views results[name][key][:, columns] .= outputs[name][key][
                    :, 1:length(columns)
                ]
            end
        end
        check_boxes(results, input, mapping.tracers)
        for key in keys(times)
            ds[String(key)][:, sweep] = times[key]
        end
        ds["position"][:, sweep] = invperm(order)
        ds["darwin_first"][:, sweep] = darwin_first
        NCDatasets.sync(ds)
        julia, loop = sum(times.darwin), sum(times.loop)
        push!(ratios, julia / loop)
        if any(>(0), times.compile)
            @warn "Compilation occurred in measured solves. Review the compile variable before reporting timings." sweep
        end
        println(
            "Sweep $sweep/$samples   Darwin.jl = $julia s   MAIN_DO_LOOP = $loop s   ratio = $(last(ratios))",
        )
        println(
            "Julia compilation during integration = $(sum(times.compile)) s, GC = $(sum(times.gc)) s",
        )
        println(
            "DarOne including launch, I/O and checks = $(sum(times.wall)) s, nested DARWIN_FORCING = $(sum(times.biology)) s",
        )
        flush(stdout)
    end
    defVar(ds, "ratio", ratios, ("sweep",))
    println("Median paired Darwin.jl / MAIN_DO_LOOP = $(median(ratios))")
    interval = median_interval(ratios)
    if !isnothing(interval)
        ds.attrib["median_interval"] = collect(interval)
        println("Distribution-free median interval (at least 95%) = $interval")
    end
    ds.attrib["julia_peak_rss_mib"] = Sys.maxrss() / 2^20
    ds.attrib["complete"] = 1
    return nothing
end

function benchmark_boxes(directory, days, samples, path)
    Threads.nthreads() == 1 || error("Run the benchmark with --threads=1")
    days > 0 && samples > 0 || error("Days and samples must be positive integers")
    ispath(path) && error("Choose a new results file, $path already exists")
    isdir(dirname(abspath(path))) || error("Missing output directory for $path")
    steps = days * (86400 ÷ STEP_SECONDS)
    experiment = (; steps, interval=steps, periods=1)
    println(
        "Julia $VERSION on $(Sys.CPU_NAME), -O$(Base.JLOptions().opt_level), one thread, dt = $STEP_SECONDS s",
    )
    println("Package and script loading = $load_seconds s")
    config, metadata = box_reference(directory)
    batch_size = metadata["batch_size"]
    prep = @elapsed begin
        surface = surface_boxes()
        # Stable temperature bands across sweeps, including the two extremes.
        sort!(surface.cells; by=i -> surface.temperature[i])
        input = box_input(batch_size, false, surface)
    end
    construction = @timed box_model()
    model = construction.value
    mapping = box_mapping(model, metadata)
    (; palatability) = mapping
    traits = feeding_traits(config, palatability)
    reference = (; config, traits, palatability, batch_size)
    println(
        "Surface data preparation = $prep s, model construction = $(construction.time) s, including $(construction.compile_time) s of compilation",
    )
    one = tile_input(input, 1:1, 1)
    output = box_output(one.initial)
    setup = @timed box_batches(model, mapping.permutation, one, box_experiment("all"), 1)
    first_step = @timed solve_batches!(output, setup.value, mapping.permutation)
    println(
        "SciML setup = $(setup.time) s, including $(setup.compile_time) s of compilation"
    )
    println(
        "First Euler solve = $(first_step.time) s, including $(first_step.compile_time) s of compilation",
    )
    NCDataset(path, "c") do ds
        ds.attrib["julia_version"] = string(VERSION)
        ds.attrib["cpu"] = Sys.cpu_info()[1].model
        ds.attrib["julia_cpu_target"] = unsafe_string(Base.JLOptions().cpu_target)
        ds.attrib["Agate"] = metadata["Agate"]
        ds.attrib["timing"] = "darwin = SciML integration, loop = MITgcm MAIN_DO_LOOP, biology = nested DARWIN_FORCING, wall = DarOne including launch, I/O and checks"
        ds.attrib["opt_level"] = Int(Base.JLOptions().opt_level)
        ds.attrib["load_seconds"] = load_seconds
        ds.attrib["construction_seconds"] = construction.time
        ds.attrib["construction_compile_seconds"] = construction.compile_time
        ds.attrib["setup_seconds"] = setup.time
        ds.attrib["setup_compile_seconds"] = setup.compile_time
        ds.attrib["first_solve_seconds"] = first_step.time
        ds.attrib["first_solve_compile_seconds"] = first_step.compile_time
        # Preserve the combined setup and solve totals used by earlier runs.
        ds.attrib["first_update_seconds"] = setup.time + first_step.time
        ds.attrib["first_compile_seconds"] = setup.compile_time + first_step.compile_time
        for (key, value) in metadata["sources"]
            ds.attrib[key] = value
        end
        return benchmark_sweeps(ds, reference, model, mapping, input, experiment, samples)
    end
    println("Saved $path")
    return report_memory()
end

if abspath(PROGRAM_FILE) == @__FILE__
    1 <= length(ARGS) <= 4 || error(
        "Usage: julia --threads=1 --project=paper paper/benchmark.jl DIRECTORY [DAYS] [SAMPLES] [RESULTS.nc]",
    )
    benchmark_boxes(
        first(ARGS),
        parse(Int, get(ARGS, 2, "10")),
        parse(Int, get(ARGS, 3, "12")),
        get(ARGS, 4, joinpath(first(ARGS), "benchmark.nc")),
    )
end
