# Run from a fresh Julia process. The reference executable is built separately.
const load_start = time_ns()
using BenchmarkTools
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

function benchmark_darone!(output, timers, reference, input, experiment)
    (; config, traits, palatability) = reference
    Threads.@threads :greedy for i in eachindex(timers)
        columns = i:length(timers):length(input.cells)
        result = native_boxes(
            config,
            traits,
            palatability,
            input.initial[:, columns],
            input.temperature[columns],
            input.par[columns],
            experiment;
            inspect_log=path -> (timers[i] = native_timers(path)),
        )
        for key in keys(output)
            @views output[key][:, columns] .= result[key]
        end
    end
    return nothing
end

function benchmark_darwin!(output, drivers, permutation, input, experiment)
    Threads.@threads :greedy for i in eachindex(drivers)
        columns = i:length(drivers):length(input.cells)
        julia_boxes!(output, drivers[i], permutation, input, columns, experiment)
    end
    return nothing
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

function measure_boxes(reference, model, mapping, surface, workers, experiment, samples)
    # Each worker receives one full native tile distributed across temperature strata.
    boxes = reference.batch_size * workers
    boxes <= length(surface.cells) || error("More boxes requested than available")
    input = box_input(boxes, true, surface)
    darone = box_output(input.initial)
    darwin = box_output(input.initial)
    permutation = mapping.permutation
    timers = fill((; loop=0.0, biology=0.0), workers)
    setup = @elapsed drivers = [box_problem(model) for _ in 1:workers]
    println("\n$workers worker(s), $boxes boxes × $(experiment.steps) steps")
    println("Julia worker setup = $setup s")

    # BenchmarkTools warms the Julia path. Warm the external driver separately.
    benchmark_darone!(darone, timers, reference, input, box_experiment("all"))
    native = map(1:samples) do _
        wall = @elapsed benchmark_darone!(darone, timers, reference, input, experiment)
        # Use the slowest concurrent process. Summing the workers counts time twice.
        return (;
            wall, loop=maximum(t -> t.loop, timers), biology=maximum(t -> t.biology, timers)
        )
    end
    trial = @benchmark benchmark_darwin!(
        $darwin, $drivers, $permutation, $input, $experiment
    ) evals = 1 samples = samples seconds = 86400
    length(trial) == samples || error("Incomplete BenchmarkTools trial")
    check_boxes((; darone, darwin), input, mapping.tracers)

    estimate = median(trial)
    julia = time(estimate) / 1e9
    wall = median(getproperty.(native, :wall))
    loop = median(getproperty.(native, :loop))
    biology = median(getproperty.(native, :biology))
    println("Median of $samples samples in seconds")
    println("DarOne with process launch, I/O and checks = $wall")
    println(
        "MITgcm worker maxima by section, MAIN_DO_LOOP = $loop, DARWIN_FORCING = $biology"
    )
    println("Darwin.jl integration = $julia, including GC = $(gctime(estimate) / 1e9)")
    println("Julia minimum allocation count = $(allocs(trial)), bytes = $(memory(trial))")
    println("Darwin.jl / MITgcm main loop wall time = $(round(julia / loop; digits=3))")
    println(
        "Throughput in box steps/s, Darwin.jl = $(boxes * experiment.steps / julia), MITgcm = $(boxes * experiment.steps / loop)",
    )
    return (; julia, loop)
end

function benchmark_boxes(directory, days, samples)
    days > 0 && samples > 0 || error("Days and samples must be positive integers")
    steps = days * (86400 ÷ STEP_SECONDS)
    experiment = (; steps, interval=steps, periods=1)
    println(
        "Julia $VERSION on $(Sys.CPU_NAME), -O$(Base.JLOptions().opt_level), $(Threads.nthreads()) threads, dt = $STEP_SECONDS s",
    )
    println("Package and script loading = $load_seconds s")
    config, metadata = box_reference(directory)
    prep = @elapsed surface = surface_boxes()
    construction = @elapsed model = box_model()
    mapping = box_mapping(model, metadata)
    (; palatability) = mapping
    traits = feeding_traits(config, palatability)
    reference = (; config, traits, palatability, batch_size=metadata["batch_size"])
    println("Surface data preparation = $prep s, model construction = $construction s")
    input = box_input(1, true, surface)
    output = box_output(input.initial)
    first_step = @elapsed julia_boxes!(
        output, box_problem(model), mapping.permutation, input, 1:1, box_experiment("all")
    )
    println("Julia ODE setup and first update including compilation = $first_step s")
    for workers in unique((1, Threads.nthreads()))
        times = measure_boxes(
            reference, model, mapping, surface, workers, experiment, samples
        )
        if workers == Threads.nthreads()
            # Scale by complete native tiles and by the longest Julia chunk.
            cells = length(surface.cells)
            factor = box_experiment("ten-year").steps / steps / 3600
            native_hours = factor * cld(cells, workers * reference.batch_size) * times.loop
            julia_hours = factor * cld(cells, workers) / reference.batch_size * times.julia
            println(
                "Projected ten-year integration for $cells boxes from loop timings, excluding setup and final NetCDF output",
            )
            println(
                "DarOne ≈ $(round(native_hours; digits=2)) h, Darwin.jl ≈ $(round(julia_hours; digits=2)) h, total ≈ $(round(native_hours + julia_hours; digits=2)) h",
            )
        end
    end
    return report_memory()
end

if abspath(PROGRAM_FILE) == @__FILE__
    1 <= length(ARGS) <= 3 || error(
        "Usage: julia --threads=N --project=paper paper/benchmark.jl DIRECTORY [DAYS] [SAMPLES]",
    )
    benchmark_boxes(
        first(ARGS), parse(Int, get(ARGS, 2, "10")), parse(Int, get(ARGS, 3, "3"))
    )
end
