import DarOne
import TOML

include("tracers.jl")

function checkout(path, repository, revision)
    run(`git init --quiet $path`)
    run(`git -C $path fetch --quiet --depth=1 https://github.com/$repository.git $revision`)
    return run(`git -C $path checkout --quiet --detach FETCH_HEAD`)
end

function parameters(input, file, group)
    nml = DarOne.read_namelist(joinpath(input, file))
    params = nml.params[only(findall(==(group), nml.groups))]
    # DarOne preserves the padding inside Fortran array indices.
    return Dict(replace(String(k), " " => "") => v for (k, v) in params)
end

function reference_inputs(input)
    ptracers = parameters(input, "data.ptracers", :PTRACERS_PARM01)
    diagnostics = parameters(input, "data.diagnostics", :diagnostics_list)
    clock = parameters(input, "data", :PARM03)
    chemistry = parameters(input, "data.gchem", :GCHEM_PARM01)
    frequencies = Dict(
        diagnostics["filename($i)"] => diagnostics["frequency($i)"] for i in 1:2
    )
    return Dict(
        "deltaTClock" => clock["deltaTClock"],
        "deltaTtracer" => clock["deltaTtracer"],
        "nsubtime" => chemistry["nsubtime"],
        "frequency_seconds" => frequencies,
        "tracers" => tracer_map(ptracers, diagnostics),
    )
end

function prepare(destination)
    ispath(destination) && error("Choose a new directory, $destination already exists")
    pins = Dict(
        split(line, '='; limit=2) for line in eachline(pkgdir(DarOne, "darwin-sources.env"))
    )

    mktempdir(dirname(abspath(destination))) do work
        root = joinpath(work, "darwin3")
        config = joinpath(root, "verification", DarOne.base_configuration)
        checkout(root, "darwinproject/darwin3", pins["DARWIN_REV"])
        checkout(config, "barbara42/dar_one_config", pins["DARONE_CONFIG_REV"])
        mkdir(joinpath(config, "build"))

        # Check both revisions with DarOne without changing the user's saved path.
        withenv("DARONE_MITGCM_PATH" => root) do
            return DarOne.darwin_root()
        end
        metadata = reference_inputs(joinpath(config, "input"))
        metadata["sources"] = merge(pins, Dict("DarOne" => string(pkgversion(DarOne))))
        open(joinpath(work, "reference.toml"), "w") do io
            return TOML.print(io, metadata; sorted=true)
        end
        return mv(work, destination)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error(
        "Usage: julia --project=validation/darone validation/darone/prepare.jl NEW_DIRECTORY",
    )
    prepare(only(ARGS))
end
