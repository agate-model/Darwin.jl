# MITgcm uses two-character labels, including at indices 100 and 101.
tracer_field(i) = i <= 99 ? "TRAC" * lpad(i, 2, '0') : ("TRAC0a", "TRAC0b")[i - 99]

function tracer_map(ptracers, diagnostics)
    n = ptracers["PTRACERS_numInUse"]
    n == 101 || error("Expected 101 DarOne tracers, found $n")

    # Diagnostic slots restart in each stream, so join by field label.
    streams = Dict{String,String}()
    for (key, value) in diagnostics
        m = match(r"^fields\(\d+,(\d+)\)$", key)
        isnothing(m) && continue
        # DarOne reads GR0050 as a one-element vector because of trailing whitespace.
        field = strip(value isa AbstractVector ? only(value) : value)
        startswith(field, "TRAC") || continue
        haskey(streams, field) && error("Duplicate diagnostic $field")
        streams[field] = diagnostics["filename($(m[1]))"]
    end

    tracers = Dict{String,Dict{String,Any}}()
    for i in 1:n
        name = strip(ptracers["PTRACERS_names($i)"])
        units = strip(ptracers["PTRACERS_units($i)"])
        field = tracer_field(i)
        isempty(name) && error("Missing tracer name at index $i")
        isempty(units) && error("Missing units for $name")
        haskey(tracers, name) && error("Duplicate tracer $name")
        stream = pop!(streams, field, nothing)
        isnothing(stream) && error("Missing diagnostic $field for $name")
        tracers[name] = Dict(
            "index" => i, "units" => units, "field" => field, "stream" => stream
        )
    end
    isempty(streams) || error("Unexpected tracer diagnostics $(keys(streams))")
    return tracers
end
