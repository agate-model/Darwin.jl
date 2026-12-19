using Darwin
using Test

include(joinpath(@__DIR__, "..", "validation", "darone", "tracers.jl"))

@testset "DarOne tracer mapping" begin
    ptracers = Dict{String,Any}("PTRACERS_numInUse" => 101)
    diagnostics = Dict{String,Any}(
        "filename(1)" => "3d",
        "filename(2)" => "chl",
        "fields(73,1)" => "PP",
        "fields(50,8)" => ["GR0050  "],
    )
    fields = ["TRAC" * string(i; pad=2) for i in 1:99]
    append!(fields, ["TRAC0a", "TRAC0b"])
    for i in eachindex(fields)
        ptracers["PTRACERS_names($i)"] = "state$i"
        ptracers["PTRACERS_units($i)"] = i <= 70 ? "mmol C/m^3" : "mg Chl a/m^3"
        # Alternate streams to catch hard-coded assumptions about tracer order.
        stream = isodd(i) ? 1 : 2
        diagnostics["fields($(cld(i, 2)),$stream)"] = fields[i] * "  "
    end

    tracers = tracer_map(ptracers, diagnostics)
    @test [tracers["state$i"]["field"] for i in 1:101] == fields
    @test tracers["state70"]["stream"] == "chl"
    @test tracers["state71"]["stream"] == "3d"
    @test tracers["state101"]["units"] == "mg Chl a/m^3"

    diagnostics["fields(51,1)"] = "TRAC0a"
    @test_throws "Duplicate diagnostic" tracer_map(ptracers, diagnostics)
    delete!(diagnostics, "fields(51,1)")
    @test_throws "Missing diagnostic TRAC0b" tracer_map(ptracers, diagnostics)
end

include(joinpath(@__DIR__, "..", "validation", "darone", "trait_tables.jl"))

@testset "DarOne trait arrays" begin
    @test trait_values("3*1", 3, Int) == [1, 1, 1]
    @test_throws "Expected 3" trait_values("2*0.0", 3)
    @test_throws "Unexpected repeat" trait_values("4*0.0", 3)
    rows = feeding_rows(Any[0.0, 0.27, "2*0.0"], ["c01", "c02"])
    @test rows["c02"][1] == 0.27
    @test rows["c01"][2] == 0.0
end
