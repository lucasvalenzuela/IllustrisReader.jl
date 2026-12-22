```@meta
CurrentModule = IllustrisReader
```

# IllustrisReader

[`IllustrisReader`](https://github.com/lucasvalenzuela/IllustrisReader.jl) reads the output of the
[IllustrisTNG](https://www.tng-project.org) and [Illustris](https://www.illustris-project.org) simulations into Julia. It implements the functions of
[`CosmoReaderBase.jl`](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/), such as `get_snapshot`,
`read_particles`, and `read_halos`, for this output. It reads
- the particles of the snapshots,
- the halos and subhalos of the group catalogs,
- the SubLink, SubLink_gal, and LHaloTree merger trees.

All of these are read from the HDF5 files of the simulations, in the directory layout of the IllustrisTNG data release.

The [Guide](@ref) describes how a simulation is set up and what is specific to IllustrisTNG. The functions that read the
data are introduced in the [Quick Start](@extref CosmoReaderBase Quick-Start) of CosmoReaderBase, and the particles
are handled with [`CosmoParticles.jl`](https://lucasvalenzuela.github.io/CosmoParticles.jl/stable/).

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

Create a simulation with [`TNG50`](@ref), [`TNG100`](@ref), or [`TNG300`](@ref), whose argument is the resolution level,
[`TNGCluster`](@ref), or [`Illustris`](@ref) for the original Illustris simulations.
The directories of the IllustrisTNG simulations are looked for in the directory given by the environment variable `TNG_DIR`, or in
`~/sims.TNG` if it is not set (see [Creating a simulation](@ref)). The functions of `CosmoReaderBase.jl` then find the
snapshots and read particles, halos, and merger trees. Values are returned in physical units (M☉, kpc, km/s, without
factors of h) unless you pass `units=:comoving` or `units=:sim`.
```julia
using IllustrisReader

sim = TNG50(1)  # TNG50(1, :dm) for TNG50-1-Dark
```
The following examples use a small simulation called Box:
```jldoctest; setup = :(using IllustrisReader; sim = IllustrisSimulation(Main.IllustrisReaderDocs.DIR; name="Box"))
julia> snapshot = get_snapshot(sim, 99)
Snapshot 99 of Box at z = 0.0
 available: particle data and group catalog

julia> typeprops = [:gas => [:id, :pos, :mass]];  # positions and masses of the gas particles

julia> pc = read_particles(snapshot, typeprops);

julia> size(pc[:gas][:pos])
(3, 35)

julia> subhalos = read_subhalos(snapshot, [:pos, :vmax]);

julia> length(subhalos)
5

julia> progenitor = first_progenitor(Subhalo(snapshot, 0))
Subhalo 0 at z = 1.0 in Box
```

[`particle_properties(snapshot)`](@extref CosmoReaderBase.particle_properties),
[`halo_properties(snapshot)`](@extref CosmoReaderBase.halo_properties), and
[`subhalo_properties(snapshot)`](@extref CosmoReaderBase.subhalo_properties) list the supported properties, of which the
files of a snapshot can have only some. They are also listed in [Properties](@ref).
