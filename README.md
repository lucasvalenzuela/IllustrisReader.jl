# IllustrisReader

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://lucasvalenzuela.github.io/IllustrisReader.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://lucasvalenzuela.github.io/IllustrisReader.jl/dev/)
[![Build Status](https://github.com/lucasvalenzuela/IllustrisReader.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/lucasvalenzuela/IllustrisReader.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/lucasvalenzuela/IllustrisReader.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/lucasvalenzuela/IllustrisReader.jl)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

IllustrisReader reads the particles, halos, subhalos, and merger trees of the IllustrisTNG and Illustris simulations into
Julia. It uses the functions of [CosmoReaderBase.jl](https://lucasvalenzuela.github.io/CosmoReaderBase.jl/stable/), so the
same code also works with its readers for other simulations.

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

Values are in physical units (M☉, kpc, km/s, without factors of h) by default.

This works without any setup on the [JupyterLab server of IllustrisTNG](https://www.tng-project.org/data/lab/). For other
computers, the [documentation](https://lucasvalenzuela.github.io/IllustrisReader.jl/stable/) explains where to put the
files, and how to read the data in more detail.
