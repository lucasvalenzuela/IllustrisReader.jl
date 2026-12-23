```@meta
CurrentModule = IllustrisReader
```

# Reference

## Simulations and configs

```@docs
TNG50
TNG100
TNG300
TNGCluster
Illustris
IllustrisSimulation
IllustrisReaderConfig
Cosmology.cosmology(::IllustrisSimulation)
IllustrisReader.get_tng_dir
IllustrisReader.get_illustris_dir
IllustrisReader.clear_cache!
IllustrisReader.clear_runs!
```

## Default configs

```@docs
IllustrisReader.default_particle_types
IllustrisReader.default_particle_config
IllustrisReader.default_halo_config
IllustrisReader.default_subhalo_config
```

## Snapshot functions

```@docs
IllustrisSnapshot
CosmoReaderBase.has_snapdata(::IllustrisSnapshot)
CosmoReaderBase.has_subdata(::IllustrisSnapshot)
CosmoParticles.redshift(::IllustrisSnapshot)
```

## Particle functions

```@docs
CosmoReaderBase.read_particles(::IllustrisSnapshot, ::AbstractVector{<:Union{Tuple,Pair}})
IllustrisReader.read_tracers
```

## Merger tree functions and types

```@docs
CosmoReaderBase.has_tree(::IllustrisSimulation)
CosmoReaderBase.get_tree(::IllustrisSimulation)
IllustrisReader.IllustrisMergerTree
IllustrisReader.IllustrisMergerTreeNode
```
