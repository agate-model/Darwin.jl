import NCDatasets

include("prepare.jl")
include("build.jl")

const STEP_SECONDS = 10800.0

function configure_silicon(config)
    # Snapshots are labelled at the start of an iteration. Two give t = 0 and 3 h.
    DarOne.update_end_time(config, 2)
    DarOne.update_POSi(config, 1.0)
    DarOne.update_param(config, "data.darwin", "DARWIN_FORCING_PARAMS", "windconst", 0.0)
    DarOne.update_all_diagnostic_freqs(config, -STEP_SECONDS, [1, 2])
    for i in 1:2
        DarOne.update_param(
            config, "data.diagnostics", "diagnostics_list", "timePhase($i)", 0.0
        )
        DarOne.update_param(
            config, "data.diagnostics", "diagnostics_list", "fileFlags($i)", "D"
        )
    end
end

function check_snapshots(rundir, tracers, mode)
    output = only(filter(startswith("ecco_gud_"), readdir(rundir)))
    folder = joinpath(rundir, output)
    initial = Dict("DIC" => 2000.0, "ALK" => 2300.0, "POSi" => 1.0)
    # At 20 °C the remineralisation factor is one. The pinned kPOSi is in s⁻¹.
    transfer = mode == "stock" ? 0.0 : 1.5432e-7 * STEP_SECONDS
    changes = Dict("POSi" => -transfer, "SiO2" => transfer)
    silicon = Dict{String,Vector{Float64}}()
    for stream in unique(t["stream"] for t in values(tracers))
        file = only(filter(startswith("$stream."), readdir(folder)))
        NCDatasets.NCDataset(joinpath(folder, file)) do ds
            time = NCDatasets.variable(ds, "T")
            startswith(time.attrib["units"], "seconds since") ||
                error("Unexpected time units in $file")
            time[:] == [0, STEP_SECONDS] && ds["iter"][:] == [0, 1] ||
                error("Unexpected snapshot times in $file")
            for (name, tracer) in tracers
                tracer["stream"] == stream || continue
                field = ds[tracer["field"]]
                size(field) == (1, 1, 1, 2) && eltype(field) == Float64 ||
                    error("Unexpected shape or precision for $name in $file")
                a, b = field[1, 1, 1, :]
                a == get(initial, name, 0.0) ||
                    error("Unexpected initial $name in $mode: $a")
                expected = get(changes, name, 0.0)
                isapprox(b - a, expected; atol=1e-13, rtol=0) ||
                    error("$mode $name increment: expected $expected, got $(b - a)")
                haskey(changes, name) && (silicon[name] = [a, b])
            end
        end
    end
    return silicon
end

function run_silicon(directory, mode, results)
    root = joinpath(abspath(directory), mode)
    withenv("DARONE_MITGCM_PATH" => root) do
        executable = DarOne.executable_path()
        build = TOML.parsefile(joinpath(dirname(executable), "build.toml"))
        build["mode"] == mode || error("Wrong build for $mode")
        file_hash(executable) == build["sha256"]["mitgcmuv"] ||
            error("Executable changed: $executable")
        config, rundir = DarOne.create_MITgcm_config(basename(results))
        ispath(dirname(rundir)) && error("Run already exists: $rundir")
        # setup changes the working directory while rewriting data.radtrans.
        cd(pwd()) do
            return DarOne.setup(config)
        end
        configure_silicon(config)

        # DarOne's tracked parameters can differ from the files read by MITgcm.
        reference = TOML.parsefile(joinpath(directory, "reference.toml"))
        inputs = reference_inputs(rundir)
        inputs["tracers"] == reference["tracers"] || error("Tracer layout changed")
        inputs["deltaTClock"] == inputs["deltaTtracer"] == STEP_SECONDS &&
        inputs["nsubtime"] == 1 ||
            error("Expected one biological step per three-hour iteration")
        all(==(-STEP_SECONDS), values(inputs["frequency_seconds"])) ||
            error("Expected three-hour snapshots in both streams")
        parameters(rundir, "data", :PARM01)["tRef"] == 20 || error("Expected a 20 °C box")
        DarOne.dar_one_run(config)
        inputs["silicon"] = check_snapshots(rundir, inputs["tracers"], mode)
        inputs["time_seconds"] = [0, STEP_SECONDS]
        @info "Silicon snapshots" mode POSi = inputs["silicon"]["POSi"] SiO2 = inputs["silicon"]["SiO2"]

        inputs["sources"] = reference["sources"]
        inputs["build"] = build
        inputs["run"] = relpath(rundir, directory)
        files = filter(f -> f == "eedata" || startswith(f, "data"), readdir(rundir))
        inputs["namelist_sha256"] = Dict(f => file_hash(joinpath(rundir, f)) for f in files)
        open(joinpath(results, "$mode.toml"), "w") do io
            return TOML.print(io, inputs; sorted=true)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error(
        "Usage: julia --project=validation/darone validation/darone/silicon.jl DIRECTORY",
    )
    directory = abspath(only(ARGS))
    results = mktempdir(directory; prefix="silicon-", cleanup=false)
    for mode in ("stock", "cycling")
        run_silicon(directory, mode, results)
    end
    @info "Both silicon checks passed" results
end
