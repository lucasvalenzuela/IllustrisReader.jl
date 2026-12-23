"""
    struct IllustrisSnapshot <: AbstractSnapshot{IllustrisSimulation}
        sim::IllustrisSimulation
        id::Int
        snapbase::Union{Nothing,String}
        subbase::Union{Nothing,String}
    end

Snapshot of an [`IllustrisSimulation`](@ref), returned by the snapshot functions of CosmoReaderBase, e.g.,
`get_snapshot(sim, id)`.

# Fields
- `sim`: the simulation
- `id`: the ID of the snapshot
- `snapbase`: the path of the particle files without the endings `.0.hdf5`, `.1.hdf5`, …, e.g.,
  `path/to/TNG50-1/output/snapdir_099/snap_099`, or `nothing` if the snapshot has no particle files
- `subbase`: the same for the group catalog, e.g., `path/to/TNG50-1/output/groups_099/fof_subhalo_tab_099`, or `nothing`
  if the snapshot has no group catalog
"""
struct IllustrisSnapshot <: AbstractSnapshot{IllustrisSimulation}
    sim::IllustrisSimulation
    id::Int
    snapbase::Union{Nothing,String}
    subbase::Union{Nothing,String}
end

Base.:(==)(s1::IllustrisSnapshot, s2::IllustrisSnapshot) = s1.sim == s2.sim && s1.id == s2.id
Base.hash(s::IllustrisSnapshot, h::UInt) =
    hash(CosmoReaderBase.get_dir(s.sim), hash(s.id, hash(:IllustrisSnapshot, h)))

"""
    CosmoReaderBase.has_snapdata(s::IllustrisSnapshot) -> Bool

Returns whether the snapshot has particle files.

# Examples
```jldoctest
julia> has_snapdata(get_last_snapshot(sim))
true
```
"""
CosmoReaderBase.has_snapdata(s::IllustrisSnapshot) = !isnothing(s.snapbase)

"""
    CosmoReaderBase.has_subdata(s::IllustrisSnapshot) -> Bool

Returns whether the snapshot has a group catalog.

# Examples
```jldoctest
julia> has_subdata(get_last_snapshot(sim))
true
```
"""
CosmoReaderBase.has_subdata(s::IllustrisSnapshot) = !isnothing(s.subbase)

# The path of the file with the number `i` of the files with the base path `base`.
_file(base, i) = string(base, ".", i, ".hdf5")

# The sorted IDs of the directories of snapshots and group catalogs, which are listed once.
_snapshot_ids(sim::IllustrisSimulation) =
    _cached!(() -> _find_snapshot_ids(sim), _cache(sim).snapshotids, nothing)

function _find_snapshot_ids(sim::IllustrisSimulation)
    ids = Int[]
    for name in readdir(_output_dir(sim); sort=false)
        occursin(r"^(snapdir|groups)_[0-9]{3}$", name) && push!(ids, parse(Int, last(name, 3)))
    end
    return unique!(sort!(ids))
end

_output_dir(sim::IllustrisSimulation) = joinpath(CosmoReaderBase.get_dir(sim), "output")

# The snapshot `id`, which can be without files. Its files are looked for once and only when the snapshot is needed,
# since this takes up to a tenth of a second for each snapshot on network file systems.
_snapshot(sim::IllustrisSimulation, id::Int) =
    _cached!(() -> _find_snapshot(sim, id), _cache(sim).snapshots, id)::IllustrisSnapshot

function _find_snapshot(sim::IllustrisSimulation, id::Int)
    padded = lpad(id, 3, '0')
    snapbase = joinpath(_output_dir(sim), "snapdir_$padded", "snap_$padded")
    subbase = joinpath(_output_dir(sim), "groups_$padded", "fof_subhalo_tab_$padded")
    existing(base) = isfile(_file(base, 0)) ? base : nothing
    return IllustrisSnapshot(sim, id, existing(snapbase), existing(subbase))
end

_has_files(s, forcesnap, forcesub) =
    (has_snapdata(s) || has_subdata(s)) && (!forcesnap || has_snapdata(s)) && (!forcesub || has_subdata(s))

# The first snapshot with the requested files among the snapshots `ids`, in their order, or `nothing`.
function _first_with_files(sim, ids; forcesnap::Bool=false, forcesub::Bool=false)
    for id in ids
        s = _snapshot(sim, id)
        _has_files(s, forcesnap, forcesub) && return s
    end
    return nothing
end

function CosmoReaderBase.get_snapshot(sim::IllustrisSimulation, snapshotid::Integer)
    id = Int(snapshotid)
    if insorted(id, _snapshot_ids(sim))
        s = _snapshot(sim, id)
        _has_files(s, false, false) && return s
    end
    throw(
        ArgumentError(
            "snapshot $id of $(CosmoReaderBase.get_name(sim)) has no particle files or group catalog in " *
            _output_dir(sim),
        ),
    )
end

function CosmoReaderBase.snapshots(
    sim::IllustrisSimulation;
    rev::Bool=false,
    forcesnap::Bool=false,
    forcesub::Bool=false,
)
    snaps = IllustrisSnapshot[_snapshot(sim, id) for id in _snapshot_ids(sim)]
    filter!(s -> _has_files(s, forcesnap, forcesub), snaps)
    return rev ? reverse!(snaps) : snaps
end

CosmoReaderBase.get_first_snapshot(sim::IllustrisSimulation; kwargs...) =
    _something_or_throw(sim, _first_with_files(sim, _snapshot_ids(sim); kwargs...))
CosmoReaderBase.get_last_snapshot(sim::IllustrisSimulation; kwargs...) =
    _something_or_throw(sim, _first_with_files(sim, Iterators.reverse(_snapshot_ids(sim)); kwargs...))

function _something_or_throw(sim, s)
    isnothing(s) || return s
    throw(ArgumentError("$(CosmoReaderBase.get_name(sim)) has no snapshots with the requested files"))
end

function CosmoReaderBase.prev_snapshot(s::IllustrisSnapshot; kwargs...)
    sim = get_simulation(s)
    ids = _snapshot_ids(sim)
    before = view(ids, firstindex(ids):(searchsortedfirst(ids, s.id) - 1))
    return _first_with_files(sim, Iterators.reverse(before); kwargs...)
end

function CosmoReaderBase.next_snapshot(s::IllustrisSnapshot; kwargs...)
    sim = get_simulation(s)
    ids = _snapshot_ids(sim)
    after = view(ids, (searchsortedlast(ids, s.id) + 1):lastindex(ids))
    return _first_with_files(sim, after; kwargs...)
end

# The parameters in the header of the snapshot, which are read once.
_params(s::IllustrisSnapshot) = _cached!(() -> _read_params(s), _cache(get_simulation(s)).params, s.id)

function _read_params(s::IllustrisSnapshot)
    # the group catalogs are smaller files with the same parameters
    file = _file(something(s.subbase, s.snapbase), 0)
    return h5open(file, "r") do f
        h = attributes(f["Header"])
        value(name) = Float64(read(h[name]))
        SnapshotParams(
            value("BoxSize"),
            value("HubbleParam"),
            value("Omega0"),
            value("OmegaLambda"),
            value("Redshift"),
            value("Time"),
        )
    end
end

# The parameters of the unit conversions.
function _snapparams(s::IllustrisSnapshot)
    p = _params(s)
    return CosmoReaderBase.SnapParams(p.h0, p.z)
end

"""
    CosmoParticles.redshift(s::IllustrisSnapshot)

Returns the redshift of the snapshot from its header.

# Examples
```jldoctest
julia> redshift(get_snapshot(sim, 98))
1.0
```
"""
CosmoParticles.redshift(s::IllustrisSnapshot) = _params(s).z

# The compact form, e.g., in collections and error messages, leaves out the simulation and its config.
Base.show(io::IO, s::IllustrisSnapshot) =
    print(io, "Snapshot ", s.id, " of ", CosmoReaderBase.get_name(get_simulation(s)))

function Base.show(io::IO, ::MIME"text/plain", s::IllustrisSnapshot)
    printstyled(io, "Snapshot $(s.id)"; bold=true)
    println(
        io,
        " of ",
        CosmoReaderBase.get_name(get_simulation(s)),
        " at z = ",
        round(redshift(s); sigdigits=4),
    )
    available = [
        name for (has, name) in ((has_snapdata(s), "particle data"), (has_subdata(s), "group catalog")) if has
    ]
    print(io, " available: ", join(available, " and "))
end

_property_config(config::IllustrisReaderConfig, ::Type{<:AbstractParticles}) = config.particle_config
_property_config(config::IllustrisReaderConfig, ::Type{<:Halo}) = config.halo_config
_property_config(config::IllustrisReaderConfig, ::Type{<:Subhalo}) = config.subhalo_config
_property_config(::IllustrisReaderConfig, ::Type) = nothing

function CosmoReaderBase.property_identifiers(
    s::IllustrisSnapshot,
    prop::Symbol,
    T::Type{<:Union{AbstractParticles,CosmoReaderBase.AbstractHalo}},
)
    c = _property_config(CosmoReaderBase.get_config(get_simulation(s)), T)
    (isnothing(c) || !haskey(c, prop)) && return [prop]
    return propertyidentifiers(c, c[prop])
end
