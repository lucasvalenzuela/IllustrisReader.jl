module IllustrisReader

using Reexport

@reexport using CosmoReaderBase
using CosmoReaderBase: AbstractCosmoReaderConfig
using CosmoReaderBase.ConfigManager
@reexport using CosmoParticles
using Cosmology: Cosmology, cosmology
using FillArrays: Fill
using HDF5: HDF5, attributes, create_group, h5open
using NamedRowArrays: NamedRowArray
using PrecompileTools: @compile_workload, @setup_workload
@reexport using Unitful, UnitfulAstro

export IllustrisSimulation, IllustrisReaderConfig, IllustrisSnapshot
export TNG50, TNG100, TNG300, TNGCluster, Illustris
export has_snapdata, has_subdata

export ConfigManager

public default_particle_types, default_particle_config, default_halo_config, default_subhalo_config
public get_tng_dir, get_illustris_dir, clear_cache!, clear_runs!
public IllustrisMergerTree, IllustrisMergerTreeNode

include("cache.jl")
include("defaults.jl")
include("config.jl")
include("simulation.jl")
include("snapshot.jl")
include("halos.jl")
include("particles.jl")
include("mergertrees.jl")
include("runs.jl")
include("precompile.jl")

end
