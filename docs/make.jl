using IllustrisReader
using Documenter
using DocumenterInterLinks

include("doctestsetup.jl")

links = InterLinks(
    "Julia" => "https://docs.julialang.org/en/v1/",
    "CosmoReaderBase" => "https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/",
    "CosmoParticles" => "https://lucasvalenzuela.github.io/CosmoParticles.jl/stable/",
    "MergerTreeInterface" => "https://lucasvalenzuela.github.io/MergerTreeInterface.jl/stable/",
    "NamedRowArrays" => "https://lucasvalenzuela.github.io/NamedRowArrays.jl/stable/",
)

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
    pages=["Home" => "index.md", "Guide" => "guide.md", "Reference" => "reference.md"],
)

deploydocs(; repo="github.com/lucasvalenzuela/IllustrisReader.jl", devbranch="main")
