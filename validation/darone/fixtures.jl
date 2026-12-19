import SHA
import TOML

const DARONE_FIXTURE = normpath(@__DIR__, "..", "..", "test", "fixtures", "darone-v1")

# Checkouts may use CRLF. Raw DarOne manifests are hashed byte for byte by traits.jl.
text_hash(path) = bytes2hex(SHA.sha256(replace(read(path, String), "\r\n" => "\n")))

function load_fixture(dir=DARONE_FIXTURE)
    path = joinpath(dir, "reference.toml")
    manifest = TOML.parsefile(joinpath(dir, "provenance.toml"))
    text_hash(path) == manifest["reference_sha256"] || error("Checksum mismatch in $path")
    return TOML.parsefile(path)
end

function collect_reference(results)
    traits = joinpath(results, "traits.toml")
    reference = TOML.parsefile(traits)
    provenance = pop!(reference, "provenance")
    provenance["traits_sha256"] = bytes2hex(open(SHA.sha256, traits))
    reference["sources"] = pop!(provenance, "sources")
    runs = map(("stock", "cycling")) do mode
        path = joinpath(results, "$mode.toml")
        bytes2hex(open(SHA.sha256, path)) == provenance[mode]["manifest_sha256"] ||
            error("$path does not match traits.toml")
        run = TOML.parsefile(path)
        run["sources"] == reference["sources"] ||
            error("Different source revisions in $path")
        run["build"]["mode"] == mode || error("Wrong build in $path")
        provenance[mode]["executable_sha256"] = run["build"]["sha256"]["mitgcmuv"]
        return run
    end
    stock, cycling = runs
    for key in (
        "tracers",
        "time_seconds",
        "deltaTtracer",
        "deltaTClock",
        "nsubtime",
        "frequency_seconds",
        "namelist_sha256",
    )
        stock[key] == cycling[key] || error("Stock and cycling differ in $key")
    end

    # silicon.jl verifies a 20 °C box and records the two snapshots in native units.
    reference["silicon"] = Dict(
        "temperature_C" => 20.0,
        "time_seconds" => stock["time_seconds"],
        "step_seconds" => stock["deltaTtracer"],
        "nsubtime" => stock["nsubtime"],
        "tracers" => Dict(k => stock["tracers"][k] for k in ("POSi", "SiO2")),
        "stock" => stock["silicon"],
        "cycling" => cycling["silicon"],
    )
    provenance["namelist_sha256"] = stock["namelist_sha256"]
    return reference, provenance
end

function write_fixture(dir, reference, provenance)
    # A previous reference is never updated in place.
    mkdir(dir)
    path = joinpath(dir, "reference.toml")
    open(path, "w") do io
        return TOML.print(io, reference; sorted=true)
    end
    provenance = copy(provenance)
    provenance["reference_sha256"] = text_hash(path)
    provenance["generator_sha256"] = Dict(
        f => text_hash(joinpath(@__DIR__, f)) for
        f in readdir(@__DIR__) if endswith(f, ".jl")
    )
    open(joinpath(dir, "provenance.toml"), "w") do io
        return TOML.print(io, provenance; sorted=true)
    end
end

# Allow roundoff between builds, preserving exact zeros, labels and integer flags.
function compare_reference(expected, actual, path="reference")
    if expected isa AbstractDict && actual isa AbstractDict
        keys(expected) == keys(actual) || error("Different keys at $path")
        for key in sort!(collect(keys(expected)))
            compare_reference(expected[key], actual[key], "$path.$key")
        end
    elseif expected isa AbstractVector && actual isa AbstractVector
        length(expected) == length(actual) || error("Different lengths at $path")
        for i in eachindex(expected)
            compare_reference(expected[i], actual[i], "$path[$i]")
        end
    elseif expected isa Float64 && actual isa Float64
        isapprox(expected, actual; rtol=1e-12, atol=0) ||
            error("$path: expected $expected, got $actual")
    elseif typeof(expected) != typeof(actual) || expected != actual
        error("$path: expected $expected, got $actual")
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) in (1, 2) ||
        error("Usage: julia validation/darone/fixtures.jl RESULTS [NEW_DIRECTORY]")
    reference, provenance = collect_reference(first(ARGS))
    if length(ARGS) == 1
        compare_reference(load_fixture(), reference)
        @info "DarOne traits and silicon snapshots match" fixture = DARONE_FIXTURE
    else
        write_fixture(last(ARGS), reference, provenance)
        @info "Wrote DarOne fixture" path = last(ARGS)
    end
end
