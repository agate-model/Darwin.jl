# DarOne reads Fortran repeats such as 31*1 as strings, even in mixed numeric arrays.
function trait_values(value, n, T=Float64)
    values = T[]
    for token in (value isa AbstractVector ? value : (value,))
        if token isa Number
            push!(values, token)
        else
            count, number = split(token, '*')
            copies = parse(Int, count)
            0 < copies <= n - length(values) || error("Unexpected repeat count in $token")
            append!(values, fill(parse(T, number), copies))
        end
    end
    length(values) == n || error("Expected $n trait values, got $(length(values))")
    all(isfinite, values) || error("Non-finite trait value")
    return values
end

# The first Fortran index (prey) varies fastest. Each output row lists predators.
function feeding_rows(values, ids)
    n = length(ids)
    matrix = reshape(trait_values(values, n^2), n, n)
    return Dict(id => matrix[i, :] for (i, id) in enumerate(ids))
end
