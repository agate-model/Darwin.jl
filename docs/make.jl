using Darwin
using Documenter
using Literate

Literate.markdown(
    joinpath(@__DIR__, "..", "examples", "getting_started.jl"),
    joinpath(@__DIR__, "src", "generated");
    credit=false,
)

makedocs(;
    sitename="Darwin.jl",
    modules=[Darwin],
    remotes=nothing,
    format=Documenter.HTML(; prettyurls=false, edit_link=nothing, repolink=nothing),
    pages=["Home" => "index.md", "Getting started" => "generated/getting_started.md"],
)
