# The type in the files of the stars and the wind particles, and the particle type as which the latter are read.
const _STARS = "PartType4"
const _WIND = :wind

"""
    IllustrisReaderConfig(; name, kwargs...)

Config of an Illustris or IllustrisTNG simulation. A config belongs to the directory of the first simulation that uses
it, since it holds the objects read from the files of the simulation.

# Keyword arguments
- `name`: name of the simulation
- `particle_types::ParticleTypeConfig{String}=default_particle_types()`: the particle types, see
  [`default_particle_types`](@ref IllustrisReader.default_particle_types)
- `particle_config::PropertyConfig{String}=default_particle_config()`: the particle properties, see
  [`default_particle_config`](@ref IllustrisReader.default_particle_config). It has to include the positions `:pos`,
  whose units are also those of the box.
- `halo_config::PropertyConfig{String}=default_halo_config()`: the halo properties, see
  [`default_halo_config`](@ref IllustrisReader.default_halo_config)
- `subhalo_config::PropertyConfig{String}=default_subhalo_config()`: the subhalo properties, see
  [`default_subhalo_config`](@ref IllustrisReader.default_subhalo_config)

The config holds copies of the configs it is given. To change it, change its fields, e.g., `config.particle_config`,
with `ConfigManager`.

# Examples
```jldoctest
julia> IllustrisReaderConfig(; name="TNG50-1")
Config for TNG50-1
```
"""
struct IllustrisReaderConfig <: AbstractCosmoReaderConfig
    name::String
    particle_types::ParticleTypeConfig{String}
    particle_config::PropertyConfig{String}
    halo_config::PropertyConfig{String}
    subhalo_config::PropertyConfig{String}
    cache::IllustrisCache

    function IllustrisReaderConfig(;
        name,
        particle_types::ParticleTypeConfig{String}=default_particle_types(),
        particle_config::PropertyConfig{String}=default_particle_config(),
        halo_config::PropertyConfig{String}=default_halo_config(),
        subhalo_config::PropertyConfig{String}=default_subhalo_config(),
    )
        haskey(particle_config, :pos) || throw(
            ArgumentError(
                "the particle config has to have the positions :pos, whose units are also those of the box",
            ),
        )
        haskey(particle_types, _WIND) && throw(
            ArgumentError(
                "the particle type :wind cannot be in the particle types, since it is added for the wind particles " *
                "of the type $_STARS",
            ),
        )
        return new(
            name,
            copy(particle_types),
            copy(particle_config),
            copy(halo_config),
            copy(subhalo_config),
            IllustrisCache(),
        )
    end
end

# The particle types that can be read: the ones in the files, and the wind particles after the stars, whose type in the
# files they share.
function CosmoReaderBase.particle_types(config::IllustrisReaderConfig)
    types = _file_types(config)
    i = findfirst(type -> config.particle_types[type] == _STARS, types)
    return isnothing(i) ? types : insert!(types, i + 1, _WIND)
end

# The particle types in the files, without :wind, since the type `_STARS` includes the wind particles.
_file_types(config::IllustrisReaderConfig) =
    sort!(collect(keys(config.particle_types.identifiers)); by=t -> particleindex(config.particle_types, t))
CosmoReaderBase.particle_properties(config::IllustrisReaderConfig) =
    ConfigManager.properties(config.particle_config)
CosmoReaderBase.halo_properties(config::IllustrisReaderConfig) = ConfigManager.properties(config.halo_config)
CosmoReaderBase.subhalo_properties(config::IllustrisReaderConfig) =
    ConfigManager.properties(config.subhalo_config)

Base.show(io::IO, config::IllustrisReaderConfig) = print(io, "Config for ", config.name)

function Base.show(io::IO, ::MIME"text/plain", config::IllustrisReaderConfig)
    printstyled(io, "Config"; bold=true)
    print(io, " for ", config.name)
end
