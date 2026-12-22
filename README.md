# IllustrisReader

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://lucasvalenzuela.github.io/IllustrisReader.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://lucasvalenzuela.github.io/IllustrisReader.jl/dev/)
[![Build Status](https://github.com/lucasvalenzuela/IllustrisReader.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/lucasvalenzuela/IllustrisReader.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/lucasvalenzuela/IllustrisReader.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/lucasvalenzuela/IllustrisReader.jl)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

IllustrisReader reads the output of the IllustrisTNG and Illustris simulations into Julia, through the functions of
[CosmoReaderBase.jl](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/).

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

The simulations are created with `TNG50`, `TNG100`, and `TNG300`, whose argument is the resolution level. Their
directories, such as `TNG50-1`, are looked for in the directory given by the environment variable `TNG_DIR`, or in
`~/sims.TNG` if it is not set. The keyword argument `dir` gives the directory of a simulation directly. The functions of
[CosmoReaderBase.jl](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/) then find the snapshots and read
particles, halos, and merger trees. Values are returned in physical units (M☉, kpc, km/s, without factors of h)
unless you pass `units=:comoving` or `units=:sim`. `TNGCluster` returns TNG-Cluster, and `Illustris` the original
Illustris simulations, which are looked for in `ILLUSTRIS_DIR` or `~/sims.illustris`.
```julia
using IllustrisReader

sim = TNG50(1)  # TNG50(1, :dm) for TNG50-1-Dark
snapshot = get_snapshot(sim, 99)

# halos and subhalos from the group catalog
halos = read_halos(snapshot, [:pos, :m200_crit])
subhalos = read_subhalos(snapshot, [:pos, :vmax])

# positions and masses of the gas and star particles of halo 0 (IDs start at 0)
halo = Halo(snapshot, 0)
read_particles!(halo, [:gas => [:pos, :mass], :stars => [:pos, :mass]])
halo.stars.mass

# the first progenitor of subhalo 0, and its merger tree with the properties of all nodes
subhalo = Subhalo(snapshot, 0)
progenitor = first_progenitor(subhalo)
tree = read_tree(subhalo, [:pos, :vmax])
```

Reading the particles of halos and the merger trees requires the offsets files in `postprocessing/offsets`. Wind
particles, which the files store together with the stars, have their own type `:wind`.

See the [documentation](https://lucasvalenzuela.github.io/IllustrisReader.jl/stable/) for more details.
