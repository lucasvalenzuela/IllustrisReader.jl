# Setup of the doctests, included by docs/make.jl and by the doctests in CI, so that both run with the same setup.
using Documenter: DocMeta
using IllustrisReader

DocMeta.setdocmeta!(IllustrisReader, :DocTestSetup, :(using IllustrisReader); recursive=true)
