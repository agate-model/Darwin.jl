include("prepare.jl")
include("build.jl")
include("trait_tables.jl")

const PICOEUK_INPUTS = (
    "NO3" => 1.0,
    "PO4" => 0.1,
    "FeT" => 0.001,
    "O2" => 200.0,
    "c03" => 0.1,
    "c04" => 0.1,
    "Chl03" => 0.01,
    "Chl04" => 0.01,
)

function configure_picoeuk(config, tracers)
    DarOne.update_end_time(config, 1)
    for (name, value) in PICOEUK_INPUTS
        DarOne.update_tracer(config, tracers[name]["index"], value)
    end
    DarOne.update_param(config, "data.darwin", "DARWIN_FORCING_PARAMS", "windconst", 0.0)
    DarOne.update_param(config, "data.darwin", "DARWIN_PARAMS", "alpfe", 0.0)

    # Override the final class values, including MORT2 supplied by data.traits.
    for field in ("MORT", "MORT2", "BIOSINK")
        DarOne.update_param(
            config, "data.traits", "DARWIN_TRAITS", "$field(3:4)", [0.0, 0.0]
        )
    end
    # Direct and diffuse surface irradiance in W m⁻² per band.
    for (field, value) in ("RT_Ed_const" => 1.0, "RT_Es_const" => 0.5)
        DarOne.update_param(
            config, "data.radtrans", "RADTRANS_FORCING_PARAMS", field, fill(value, 13)
        )
    end
end

function picoeuk_light(line, tracers, iteration, time)
    fields = split(line)
    bands = 13
    length(fields) == 3 + bands + length(tracers) || error("Incomplete light record")
    parse(Int, fields[2]) == iteration || error("Unexpected light iteration")
    parse(Float64, fields[3]) == time || error("Unexpected light time")
    values = parse.(Float64, fields[4:end])
    all(isfinite, values) || error("Non-finite light or state at $time")
    par = values[1:bands]
    all(>=(0), par) && sum(par) > 0.1 || error("Expected illuminated box at $time")
    state = Dict(name => values[bands + tracer["index"]] for (name, tracer) in tracers)
    return Dict("light_time_seconds" => time, "par_uEin_m2_s" => par, "state" => state)
end

function check_picoeuk(rundir, tracers)
    log = only(filter(endswith("-output.txt"), readdir(rundir; join=true)))
    records = filter(startswith("DARONE_LIGHT "), readlines(log))
    length(records) == 2 || error("Expected one initialisation and one reaction")
    # The second call uses the initial state with the end-of-step light clock.
    raw = picoeuk_light(records[1], tracers, -1, 0.0)
    initial = picoeuk_light(records[2], tracers, 1, 10800.0)
    expected = Dict("DIC" => 2000.0, "ALK" => 2300.0, PICOEUK_INPUTS...)
    for (name, value) in raw["state"]
        value == get(expected, name, 0.0) || error("Unexpected input $name = $value")
        balanced = initial["state"][name]
        if name in ("Chl03", "Chl04")
            balanced > 0 && balanced != value || error("Expected rebalanced $name")
        else
            balanced == value || error("Initialisation changed $name")
        end
    end

    forcing = parameters(rundir, "darwin_params.txt", :DARWIN_FORCING_PARAMS)
    params = parameters(rundir, "darwin_params.txt", :DARWIN_PARAMS)
    iszero(forcing["WINDCONST"]) && iszero(params["ALPFE"]) ||
        error("Expected zero wind and atmospheric iron input")
    params["DARWIN_CHLINITBALANCED"] == "T" || error("Expected balanced chlorophyll")
    traits = parameters(rundir, "darwin_traits.txt", :DARWIN_TRAITS)
    for field in ("MORT", "MORT2", "BIOSINK", "BIOSWIM", "RESPRATE")
        all(iszero, trait_values(traits[field], 50)[3:4]) || error("Active $field")
    end
    optical = parameters(rundir, "darwin_traits.txt", :DARWIN_RT_DEPTRAITS)
    alpha = reshape(trait_values(optical["ALPHACHL"], 50 * 13), 50, 13)
    for i in 3:4
        all(>=(0), alpha[i, :]) && sum(alpha[i, :]) > 0 || error("Invalid ALPHACHL for $i")
    end
    return Dict(
        "raw" => raw,
        "initial" => initial,
        "alphachl" => Dict("c03" => alpha[3, :], "c04" => alpha[4, :]),
    )
end

function run_picoeuk(directory)
    reference = TOML.parsefile(joinpath(directory, "reference.toml"))
    root = joinpath(directory, "light")
    isdir(root) || build_reference(directory, "light")
    manifest = joinpath(
        root, "verification", DarOne.base_configuration, "build", "build.toml"
    )
    isfile(manifest) || error("Incomplete build. Move $root aside before retrying.")
    return withenv("DARONE_MITGCM_PATH" => root) do
        executable = DarOne.executable_path()
        build = TOML.parsefile(manifest)
        build["mode"] == "light" && file_hash(executable) == build["sha256"]["mitgcmuv"] ||
            error("Expected the traced cycling build at $executable")
        results = mktempdir(directory; prefix="picoeuk-", cleanup=false)
        config, rundir = DarOne.create_MITgcm_config(basename(results))
        ispath(dirname(rundir)) && error("Run already exists: $rundir")
        cd(pwd()) do
            return DarOne.setup(config)
        end
        configure_picoeuk(config, reference["tracers"])
        inputs = reference_inputs(rundir)
        inputs["tracers"] == reference["tracers"] || error("Tracer layout changed")
        inputs["deltaTClock"] == inputs["deltaTtracer"] == 10800 &&
        inputs["nsubtime"] == 1 ||
            error("Expected one biological step per three-hour iteration")
        temperature = parameters(rundir, "data", :PARM01)["tRef"]
        temperature == 20 || error("Expected a 20 °C box")
        DarOne.dar_one_run(config)

        inputs["picoeuk"] = check_picoeuk(rundir, inputs["tracers"])
        inputs["temperature_C"] = temperature
        inputs["sources"] = reference["sources"]
        inputs["build"] = build
        inputs["run"] = relpath(rundir, directory)
        files = filter(f -> f == "eedata" || startswith(f, "data"), readdir(rundir))
        inputs["namelist_sha256"] = Dict(f => file_hash(joinpath(rundir, f)) for f in files)
        inputs["darwin_params_sha256"] = file_hash(joinpath(rundir, "darwin_params.txt"))
        inputs["darwin_traits_sha256"] = file_hash(joinpath(rundir, "darwin_traits.txt"))
        open(joinpath(results, "picoeuk.toml"), "w") do io
            return TOML.print(io, inputs; sorted=true)
        end
        return results
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error(
        "Usage: julia --project=validation/darone validation/darone/picoeuk.jl DIRECTORY",
    )
    results = run_picoeuk(abspath(only(ARGS)))
    @info "PicoEuk initialisation and light checks passed" results
end
