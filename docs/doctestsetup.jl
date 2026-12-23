# Setup of the doctests, included by docs/make.jl and by the doctests in CI, so that both run with the same setup.
using Documenter: DocMeta
using IllustrisReader

# The mock output of a simulation of the tests, written once for all doctests.
module IllustrisReaderDocs
include(joinpath(@__DIR__, "..", "test", "mockdata.jl"))
const DIR = write_mockdata(mktempdir())
end

DocMeta.setdocmeta!(
    IllustrisReader,
    :DocTestSetup,
    quote
        using IllustrisReader
        dir = Main.IllustrisReaderDocs.DIR
        sim = IllustrisSimulation(dir; name="Box")
    end;
    recursive=true,
)
