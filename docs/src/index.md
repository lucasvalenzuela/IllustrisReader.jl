```@meta
CurrentModule = IllustrisReader
```

# IllustrisReader

[`IllustrisReader`](https://github.com/lucasvalenzuela/IllustrisReader.jl) reads the particles, halos, subhalos, and
merger trees of the [IllustrisTNG](https://www.tng-project.org) and [Illustris](https://www.illustris-project.org)
simulations into Julia. It uses the functions of
[`CosmoReaderBase.jl`](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/), so the same code also works with
its readers for other simulations.

The [Guide](@ref) explains how to read the data. The particles are handled with
[`CosmoParticles.jl`](https://lucasvalenzuela.github.io/CosmoParticles.jl/stable/).

## Installation

This package is available through the public registry
[CosmoAnalysisRegistry](https://github.com/lucasvalenzuela/CosmoAnalysisRegistry). Add the registry
once per Julia installation, together with the General registry, which provides the dependencies:
```julia
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(url="https://github.com/lucasvalenzuela/CosmoAnalysisRegistry")
```

The package requires Julia 1.12 or newer and can then be installed with:
```julia
Pkg.add("IllustrisReader")
```

## Usage

```julia
using IllustrisReader

sim = TNG50(1)  # TNG50(1, :dm) for TNG50-1-Dark
```
This works without any setup on the [JupyterLab server of IllustrisTNG](https://www.tng-project.org/data/lab/). For
other computers, see [Creating a simulation](@ref). The following examples use a small simulation called Box:
```jldoctest; setup = :(using IllustrisReader; sim = IllustrisSimulation(Main.IllustrisReaderDocs.DIR; name="Box"))
julia> snapshot = get_snapshot(sim, 99)
Snapshot 99 of Box at z = 0.0
 available: particle data and group catalog

julia> pc = read_particles(snapshot, [:gas => [:pos, :mass]]);  # in kpc and M☉

julia> size(pc.gas.pos)
(3, 35)

julia> subhalos = read_subhalos(snapshot, [:pos, :vmax]);

julia> length(subhalos)
5

julia> progenitor = first_progenitor(Subhalo(snapshot, 0))
Subhalo 0 at z = 1.0 in Box
```
All names of properties are listed in [Properties](@ref).
