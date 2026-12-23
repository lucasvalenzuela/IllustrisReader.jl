"""
    IllustrisSimulation(dir; name=basename(dir), kwargs...)
    IllustrisSimulation(config::IllustrisReaderConfig, dir)

Simulation of the Illustris or IllustrisTNG project, read from its files. The directory `dir` of the simulation, e.g.,
`path/to/TNG50-1`, holds the directory `output` with the snapshots and group catalogs. The keyword arguments are those
of [`IllustrisReaderConfig`](@ref); an original Illustris simulation needs `kind=:illustris`, and TNG-Cluster
`kind=:zoom`.

The functions [`TNG50`](@ref), [`TNG100`](@ref), [`TNG300`](@ref), [`TNGCluster`](@ref), and [`Illustris`](@ref) return
the simulations by their names.

# Examples
```jldoctest
julia> IllustrisSimulation(dir; name="Box")
Simulation: Box

julia> boxlengths(sim; unitful=true)
3-element Vector{Quantity{Float64, 𝐋, Unitful.FreeUnits{(kpc,), 𝐋, nothing}}}:
 1000.0 kpc
 1000.0 kpc
 1000.0 kpc
```
"""
const IllustrisSimulation = CosmoSimulation{IllustrisReaderConfig,String}

# The simulation holds the directory without symbolic links, so that a config is bound to its directory however the
# directory is given. The default constructor of `CosmoSimulation` creates the simulation.
function IllustrisSimulation(config::IllustrisReaderConfig, dir)
    isdir(joinpath(dir, "output")) || throw(
        ArgumentError(
            "the directory of the simulation has to hold the directory output with its snapshots, but there is no " *
            "directory $(joinpath(dir, "output"))",
        ),
    )
    path = realpath(dir)
    _bind_cache!(config.cache, path)
    return invoke(IllustrisSimulation, Tuple{Any,Any}, config, path)
end

CosmoReaderBase.CosmoSimulation(config::IllustrisReaderConfig, dir) = IllustrisSimulation(config, dir)

IllustrisSimulation(dir; name=_dir_name(dir), kwargs...) =
    IllustrisSimulation(IllustrisReaderConfig(; name, kwargs...), dir)

# The name of the directory, also if its path ends with a path separator, for which `basename` is empty.
function _dir_name(dir)
    path = abspath(dir)
    return isempty(basename(path)) ? basename(dirname(path)) : basename(path)
end

# The cache belongs to the directory of the first simulation that uses it, so that the cached objects of a directory
# are not returned for another one.
function _bind_cache!(cache::IllustrisCache, dir)
    @lock cache.dirlock begin
        isnothing(cache.dir) && (cache.dir = dir)
        cache.dir == dir || throw(
            ArgumentError(
                "the config belongs to the simulation in $(cache.dir), so it cannot be used for the simulation in " *
                "$dir; create a new config with IllustrisReaderConfig(; ...)",
            ),
        )
    end
    return cache
end

_cache(sim::IllustrisSimulation) = CosmoReaderBase.get_config(sim).cache

"""
    IllustrisReader.clear_cache!(sim::IllustrisSimulation)

Removes the objects of the simulation that are kept in memory once they are read from the files, such as the list of
snapshots, so that they are read again when they are next needed. Returns the simulation.

Merger trees and their nodes that are still in use, e.g., in a variable, keep the data that they have read.

# Examples
```jldoctest
julia> IllustrisReader.clear_cache!(sim)
Simulation: Box
```
"""
clear_cache!(sim::IllustrisSimulation) = (_clear!(_cache(sim)); sim)

"""
    Cosmology.cosmology(sim::IllustrisSimulation)

Returns the cosmology of the simulation from the parameters h, Ω_m, and Ω_Λ in the header of its last snapshot. The
cosmology has no radiation (`Tcmb=0`).

# Examples
```jldoctest
julia> cosmology(sim).h
0.5
```
"""
function Cosmology.cosmology(sim::IllustrisSimulation)
    p = _params(get_last_snapshot(sim))
    omega_k = 1 - p.omega_l - p.omega_0
    # floating point errors must not make Ω_k non-zero
    omega_k = isapprox(omega_k, 0; atol=1e-15) ? 0 : omega_k
    return cosmology(; h=p.h0, OmegaM=p.omega_0, OmegaK=omega_k, Tcmb=0)
end

CosmoReaderBase.isperiodic(::IllustrisSimulation) = true
CosmoReaderBase.is_cosmological(::IllustrisSimulation) = true

function CosmoReaderBase.boxcorners(sim::IllustrisSimulation; units::Symbol=:comoving, unitful::Bool=false)
    lengths = boxlengths(sim; units, unitful)
    return zero(lengths), lengths
end

function CosmoReaderBase.boxlengths(sim::IllustrisSimulation; units::Symbol=:comoving, unitful::Bool=false)
    units in (:sim, :comoving) || throw(
        ArgumentError(
            "the box of a simulation is given in units=:sim or units=:comoving, not units=:$units; use " *
            "boxcorners(snapshot) or boxlengths(snapshot) for physical units",
        ),
    )
    config = CosmoReaderBase.get_config(sim)
    p = _params(get_last_snapshot(sim))
    boxsize = CosmoReaderBase.convert_sim_to(
        p.boxsize,
        :pos,
        config.particle_config.units,
        CosmoReaderBase.SnapParams(p.h0, 0);
        units,
        unitful,
        propexp=config.particle_config.dist_exponents,
    )
    return fill(boxsize, 3)
end

CosmoReaderBase.get_name(sim::IllustrisSimulation) = CosmoReaderBase.get_config(sim).name

# The compact form, e.g., in collections and error messages, leaves out the config.
Base.show(io::IO, sim::IllustrisSimulation) = print(io, "Simulation: ", CosmoReaderBase.get_name(sim))

function Base.show(io::IO, ::MIME"text/plain", sim::IllustrisSimulation)
    printstyled(io, "Simulation: "; bold=true)
    print(io, CosmoReaderBase.get_name(sim))
end
