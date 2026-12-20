import NCDatasets

include("prepare.jl")
include("build.jl")
include("trait_tables.jl")
include("fixtures.jl")

const PICOEUK_FIXTURE = joinpath(dirname(DARONE_FIXTURE), "darone-picoeuk-v1")
const PICOEUK_STEP = 10800.0
const PICOEUK_SURFACE_PAR = 100.0 # µmol photons m⁻² s⁻¹
const PICOEUK_STREAMS = [1, 2, 4, 7, 11]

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
    DarOne.update_end_time(config, 2)
    DarOne.update_all_diagnostic_freqs(config, -PICOEUK_STEP, PICOEUK_STREAMS)
    for i in PICOEUK_STREAMS
        DarOne.update_param(
            config, "data.diagnostics", "diagnostics_list", "timePhase($i)", 0.0
        )
        DarOne.update_param(
            config, "data.diagnostics", "diagnostics_list", "fileFlags($i)", "D"
        )
    end
    for (name, value) in PICOEUK_INPUTS
        DarOne.update_tracer(config, tracers[name]["index"], value)
    end
    DarOne.update_param(config, "data.darwin", "DARWIN_FORCING_PARAMS", "windconst", 0.0)
    DarOne.update_param(
        config, "data.darwin", "DARWIN_FORCING_PARAMS", "PARconst", PICOEUK_SURFACE_PAR
    )
    DarOne.update_param(config, "data.darwin", "DARWIN_PARAMS", "alpfe", 0.0)

    # Override the final class values, including MORT2 supplied by data.traits.
    for field in ("MORT", "MORT2", "BIOSINK")
        DarOne.update_param(
            config, "data.traits", "DARWIN_TRAITS", "$field(3:4)", [0.0, 0.0]
        )
    end
end

function picoeuk_light(line, tracers, iteration, time)
    fields = split(line)
    length(fields) == 4 + length(tracers) || error("Expected scalar PAR and all tracers")
    parse(Int, fields[2]) == iteration || error("Unexpected light iteration")
    parse(Float64, fields[3]) == time || error("Unexpected light time")
    values = parse.(Float64, fields[4:end])
    all(isfinite, values) || error("Non-finite light or state at $time")
    par = first(values)
    0.1 < par < PICOEUK_SURFACE_PAR || error("Expected attenuated light at $time")
    state = Dict(name => values[1 + tracer["index"]] for (name, tracer) in tracers)
    return Dict("light_time_seconds" => time, "par_uEin_m2_s" => par, "state" => state)
end

function picoeuk_snapshots(folder, stream, names, units=nothing)
    file = only(filter(startswith("$stream."), readdir(folder)))
    return NCDatasets.NCDataset(joinpath(folder, file)) do ds
        time = NCDatasets.variable(ds, "T")
        startswith(time.attrib["units"], "seconds since") &&
        time[:] == [0, PICOEUK_STEP] &&
        ds["iter"][:] == [0, 1] || error("Unexpected snapshot times in $file")
        snapshots = Dict{String,Vector{Float64}}()
        for name in names
            field = ds[name]
            size(field) == (1, 1, 1, 2) && eltype(field) == Float64 ||
                error("Unexpected shape or precision for $name in $file")
            isnothing(units) ||
                field.attrib["units"] == units ||
                error("Unexpected units for $name in $file")
            pair = field[1, 1, 1, :]
            all(isfinite, pair) || error("Non-finite $name in $file")
            snapshots[name] = pair
        end
        return snapshots
    end
end

function picoeuk_step(rundir, tracers, initial, second, classes, oxygen_per_phosphorus)
    folder = joinpath(rundir, only(filter(startswith("ecco_gud_"), readdir(rundir))))
    before, after = initial["state"], second["state"]
    for stream in unique(t["stream"] for t in values(tracers))
        fields = Dict(name => t["field"] for (name, t) in tracers if t["stream"] == stream)
        states = picoeuk_snapshots(folder, stream, values(fields))
        for (name, field) in fields
            states[field] == [before[name], after[name]] ||
                error("Light trace and snapshots disagree for $name")
        end
    end
    par = picoeuk_snapshots(folder, "par", ("PAR",), "uEin/m^2/s")
    par["PAR"] == [initial["par_uEin_m2_s"], second["par_uEin_m2_s"]] ||
        error("Light trace and snapshots disagree for PAR")

    # PC can be nonzero at zero biomass. Only PP must vanish in inactive classes.
    pp_fields = ["PP" * lpad(i, 4, '0') for i in 1:31]
    production = picoeuk_snapshots(folder, "PP", pp_fields, "mmol C/m^3/s")
    for (i, field) in enumerate(pp_fields)
        i in 3:4 && continue
        all(iszero, production[field]) || error("Unexpected production in $field")
    end
    rates = picoeuk_snapshots(folder, "PC", ("PC0003", "PC0004"), "1/s")
    pc = Dict("c03" => first(rates["PC0003"]), "c04" => first(rates["PC0004"]))
    pp = Dict("c03" => first(production["PP0003"]), "c04" => first(production["PP0004"]))
    # The rates labelled 0 s drive the change from 0 to 10,800 s.
    changes = Dict(name => rate * PICOEUK_STEP for (name, rate) in pp)
    for name in keys(pp)
        pp[name] > 0 && isapprox(pp[name], pc[name] * before[name]; rtol=1e-12) ||
            error("Inconsistent PC and PP for $name")
    end
    uptake(ratio) = sum(classes[ratio][i] * changes[classes["id"][i]] for i in 3:4)
    changes["DIC"] = -sum(values(pp)) * PICOEUK_STEP
    changes["NO3"] = -uptake("R_NC")
    changes["PO4"] = -uptake("R_PC")
    changes["FeT"] = -uptake("R_FEC")
    changes["ALK"] = -changes["NO3"]
    changes["O2"] = -oxygen_per_phosphorus * changes["PO4"]
    for (name, start) in before
        if name in ("Chl03", "Chl04")
            after[name] > start || error("Expected an increase in $name")
        elseif haskey(changes, name)
            # Subtraction loses precision for large background pools such as ALK.
            change = after[name] - start
            isapprox(change, changes[name]; atol=8 * eps(start), rtol=1e-12) ||
                error("Unexpected $name increment: expected $(changes[name]), got $change")
        else
            after[name] == start || error("Inactive $name changed")
        end
    end
    return pc, pp
end

function check_picoeuk(rundir, tracers, classes)
    log = only(filter(endswith("-output.txt"), readdir(rundir; join=true)))
    records = filter(startswith("DARONE_LIGHT "), readlines(log))
    length(records) == 3 || error("Expected one initialisation and two reactions")
    # The second call uses the initial state with the end-of-step light clock.
    raw = picoeuk_light(records[1], tracers, -99, 0.0)
    initial = picoeuk_light(records[2], tracers, 1, PICOEUK_STEP)
    second = picoeuk_light(records[3], tracers, 2, 2 * PICOEUK_STEP)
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
    forcing["PARCONST"] == PICOEUK_SURFACE_PAR || error("Unexpected surface PAR")
    iszero(forcing["WINDCONST"]) && iszero(params["ALPFE"]) ||
        error("Expected zero wind and atmospheric iron input")
    params["DARWIN_CHLINITBALANCED"] == "T" || error("Expected balanced chlorophyll")
    traits = parameters(rundir, "darwin_traits.txt", :DARWIN_TRAITS)
    for field in ("MORT", "MORT2", "BIOSINK", "BIOSWIM", "RESPRATE")
        all(iszero, trait_values(traits[field], 50)[3:4]) || error("Active $field")
    end
    dependent = parameters(rundir, "darwin_traits.txt", :DARWIN_DEPENDENT_TRAITS)
    minimum_ratio = trait_values(dependent["CHL2CMIN"], 50)[3:4]
    alpha = trait_values(dependent["ALPHA_MEAN"], 50)[3:4]
    all(iszero, minimum_ratio) || error("Expected zero minimum Chl:C without RADTRANS")
    all(>(0), alpha) || error("Expected positive photosynthetic slopes")
    pc, pp = picoeuk_step(rundir, tracers, initial, second, classes, params["R_OP"])
    return Dict(
        "raw" => raw,
        "second" => second,
        "pc_per_s" => pc,
        "pp_mmol_C_m3_s" => pp,
        "initial" => initial,
        "ALPHA_MEAN" => alpha,
        "CHL2CMIN" => minimum_ratio,
    )
end

function run_picoeuk(directory)
    isfile(joinpath(directory, "reference.toml")) &&
    isdir(joinpath(directory, "darwin3")) ||
        error("Expected the directory created by prepare.jl, got $directory")
    reference = TOML.parsefile(joinpath(directory, "reference.toml"))
    baseline = load_fixture()
    reference["sources"] == baseline["sources"] &&
    reference["sources"]["DarOne"] == string(pkgversion(DarOne)) ||
        error("DarOne sources changed")
    root = joinpath(directory, "scalar-light")
    isdir(root) || build_reference(directory, "scalar-light")
    manifest = joinpath(
        root, "verification", DarOne.base_configuration, "build", "build.toml"
    )
    isfile(manifest) || error("Incomplete build. Move $root aside before retrying.")
    return withenv("DARONE_MITGCM_PATH" => root) do
        executable = DarOne.executable_path()
        build = TOML.parsefile(manifest)
        build["mode"] == "scalar-light" &&
        file_hash(executable) == build["sha256"]["mitgcmuv"] ||
            error("Expected the scalar-light cycling build at $executable")
        results = mktempdir(directory; prefix="picoeuk-", cleanup=false)
        config, rundir = DarOne.create_MITgcm_config(basename(results))
        ispath(dirname(rundir)) && error("Run already exists: $rundir")
        cd(pwd()) do
            return DarOne.setup(config)
        end
        configure_picoeuk(config, reference["tracers"])
        inputs = reference_inputs(rundir)
        diagnostics = parameters(rundir, "data.diagnostics", :diagnostics_list)
        inputs["frequency_seconds"] = Dict(
            diagnostics["filename($i)"] => diagnostics["frequency($i)"] for
            i in PICOEUK_STREAMS
        )
        all(==(-PICOEUK_STEP), values(inputs["frequency_seconds"])) ||
            error("Expected three-hour snapshots in all five streams")
        inputs["tracers"] == reference["tracers"] || error("Tracer layout changed")
        inputs["deltaTClock"] == inputs["deltaTtracer"] == PICOEUK_STEP &&
        inputs["nsubtime"] == 1 ||
            error("Expected one biological step per three-hour iteration")
        temperature = parameters(rundir, "data", :PARM01)["tRef"]
        temperature == 20 || error("Expected a 20 °C box")
        DarOne.dar_one_run(config)

        inputs["picoeuk"] = check_picoeuk(rundir, inputs["tracers"], baseline["classes"])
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

function picoeuk_fixture(inputs)
    run = inputs["picoeuk"]
    raw, initial, second = run["raw"], run["initial"], run["second"]
    # Preserve absolute endpoints so comparisons do not subtract large baselines twice.
    states = Dict(
        name => [value, second["state"][name]] for
        (name, value) in initial["state"] if value != second["state"][name]
    )
    return Dict(
        "sources" => inputs["sources"],
        "traits_reference_sha256" => text_hash(joinpath(DARONE_FIXTURE, "reference.toml")),
        "temperature_C" => inputs["temperature_C"],
        "time_seconds" => [0.0, inputs["deltaTtracer"]],
        "nsubtime" => inputs["nsubtime"],
        "raw" => Dict(name => raw["state"][name] for name in ("Chl03", "Chl04")),
        "surface_par_uEin_m2_s" => PICOEUK_SURFACE_PAR,
        "raw_par_uEin_m2_s" => raw["par_uEin_m2_s"],
        "reaction_par_uEin_m2_s" => initial["par_uEin_m2_s"],
        "reaction_light_time_seconds" => initial["light_time_seconds"],
        "ALPHA_MEAN" => run["ALPHA_MEAN"],
        "CHL2CMIN" => run["CHL2CMIN"],
        "pc_per_s" => run["pc_per_s"],
        "pp_mmol_C_m3_s" => run["pp_mmol_C_m3_s"],
        "state" => states,
        "units" => Dict(name => inputs["tracers"][name]["units"] for name in keys(states)),
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) in (1, 2) && !isempty(strip(first(ARGS))) || error(
        "Usage: julia --project=validation/darone validation/darone/picoeuk.jl DIRECTORY [NEW_FIXTURE_DIRECTORY]. Pass the directory created by prepare.jl.",
    )
    length(ARGS) == 2 && ispath(last(ARGS)) && error("Choose a new fixture directory")
    results = run_picoeuk(abspath(first(ARGS)))
    path = joinpath(results, "picoeuk.toml")
    inputs = TOML.parsefile(path)
    reference = picoeuk_fixture(inputs)
    if length(ARGS) == 1
        compare_reference(load_fixture(PICOEUK_FIXTURE), reference)
        @info "PicoEuk initialisation, light and first step match" results
    else
        provenance = Dict(
            "manifest_sha256" => file_hash(path),
            "build" => inputs["build"],
            "namelist_sha256" => inputs["namelist_sha256"],
            "darwin_params_sha256" => inputs["darwin_params_sha256"],
            "darwin_traits_sha256" => inputs["darwin_traits_sha256"],
        )
        write_fixture(last(ARGS), reference, provenance)
        @info "Wrote PicoEuk fixture" results path = last(ARGS)
    end
end
