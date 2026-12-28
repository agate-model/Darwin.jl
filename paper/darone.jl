include("build.jl")
include(joinpath(@__DIR__, "..", "validation", "darone", "trait_tables.jl"))

# DarOne writes PALAT(prey, consumer), including the non-feeding classes.
function feeding_traits(config, palatability)
    return mktempdir() do folder
        dir = mkpath(joinpath(folder, "run"))
        path = joinpath(dir, "data.traits")
        cp(joinpath(config, "input", "data.traits"), path)
        DarOne.write_palat_matrix((; folder, ID=""), palatability)
        return read(path, String)
    end
end

function mean_diagnostics(dir, interval)
    fields = [" fields($i,3) = '$(tracer_field(i))'," for i in 1:101]
    stream = """
    &diagnostics_list
     filename(3) = 'mean',
     frequency(3) = $(interval * STEP_SECONDS).,
     timePhase(3) = 0.,
     $(join(fields, "\n"))
     fields(102,3) = 'Nfix',
    """
    return replace_once(joinpath(dir, "data.diagnostics"), "&diagnostics_list", stream)
end

function native_boxes(
    config, traits, palatability, initial, temperature, par, experiment; inspect_log=nothing
)
    executable = joinpath(config, "build", "mitgcmuv")
    (; steps, interval, periods) = experiment
    return mktempdir() do dir
        for path in readdir(joinpath(config, "input"); join=true)
            isfile(path) && cp(path, joinpath(dir, basename(path)))
        end
        write(joinpath(dir, "data.traits"), traits)
        if steps > 1
            replace_once(joinpath(dir, "data"), " nenditer=2,", " nenditer=$steps,")
            mean_diagnostics(dir, interval)
        end
        write(joinpath(dir, "theta.bin"), hton.(temperature))
        write(joinpath(dir, "light.bin"), hton.(par))
        for i in axes(initial, 1)
            write(joinpath(dir, "tr$i.bin"), hton.(initial[i, :]))
        end

        log = joinpath(dir, "run.log")
        process = open(log, "w") do io
            return run(
                pipeline(ignorestatus(Cmd(`$executable`; dir)); stdout=io, stderr=io)
            )
        end
        output = open(log) do io
            seek(io, max(0, filesize(log) - 2000))
            return read(io, String)
        end
        success(process) && occursin("Execution ended Normally", output) ||
            error("DarOne run failed\n", output)

        isnothing(inspect_log) || inspect_log(log)

        # MDS files are big-endian with x varying fastest, including the padded tile.
        function fields(name, step, count)
            path = joinpath(dir, "$name.$(lpad(step, 10, '0')).data")
            values = Matrix{Float64}(undef, length(par), count)
            filesize(path) == sizeof(values) || error("Unexpected size for $path")
            return permutedims(ntoh.(read!(path, values)))
        end
        actual = parameters(dir, "darwin_traits.txt", :DARWIN_TRAITS)
        trait_values(actual["PALAT"], 2500) == vec(palatability) || error("PALAT mismatch")
        fields("PTRACERS", 0, 101) == initial || error("Initial state mismatch")
        forcing = fields("forcing", 1, 2)
        forcing[1, :] == par || error("PAR mismatch")
        all(isapprox.(forcing[2, :], temperature; atol=1e-13, rtol=0)) ||
            error("Temperature mismatch")
        first_step = fields("step", 1, 101)
        steps == 1 && return (; first_step, average=first_step, final=first_step)

        average = zeros(size(initial))
        for step in interval:interval:steps
            values = fields("mean", step, 102)
            all(isfinite, values) || error("Non-finite DarOne mean at step $step")
            all(iszero, view(values, 102, :)) || error("Nonzero nitrogen fixation")
            if step > steps - periods * interval
                average .+= view(values, 1:101, :) ./ periods
            end
        end
        return (; first_step, average, final=fields("PTRACERS", steps, 101))
    end
end
