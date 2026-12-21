using IllustrisReader
using Documenter
using DocumenterInterLinks

include("doctestsetup.jl")

links = InterLinks("Julia" => "https://docs.julialang.org/en/v1/")

makedocs(;
    modules=[IllustrisReader],
    plugins=[links],
    authors="Lucas Valenzuela",
    sitename="IllustrisReader.jl",
    format=Documenter.HTML(;
        canonical="https://lucasvalenzuela.github.io/IllustrisReader.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=["Home" => "index.md"],
)

deploydocs(; repo="github.com/lucasvalenzuela/IllustrisReader.jl", devbranch="main")
