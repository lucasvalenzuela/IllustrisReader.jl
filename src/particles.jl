# The particles of each type are split over the files of a snapshot. They are ordered by halo and within it by subhalo,
# so the particles of a halo or subhalo are consecutive, but can be spread over several files. Opening a file takes much
# longer than reading a few datasets, so each file is opened once for all types and fields that are read.

# The particle type of the Monte Carlo tracers, which have the IDs TracerID instead of ParticleIDs.
const _TRACERS = "PartType3"
const _TRACERS_INDEX = 4
# The indices of the particle types in the files that hold tracers: gas, stars and wind particles, and black holes.
const _PARENT_INDICES = (1, 5, 6)
# The field of the tracers with the ID of the gas cell, star, wind particle, or black hole that holds the tracer.
const _PARENT_ID = "ParentID"

# The field that is positive for stars and at most 0 for wind particles, which have the same type in the files.
const _FORMATION_TIME = "GFM_StellarFormationTime"

_particle_info(s::IllustrisSnapshot) =
    _cached!(() -> _read_particle_info(s), _cache(get_simulation(s)).particles, s.id)

function _read_particle_info(s::IllustrisSnapshot)
    has_snapdata(s) || throw(ArgumentError("$s has no particle files"))
    nfiles, totals, masses = h5open(_file(s.snapbase, 0), "r") do f
        h = attributes(f["Header"])
        low, high = read(h["NumPart_Total"]), read(h["NumPart_Total_HighWord"])
        Int(read(h["NumFilesPerSnapshot"])),
        Int.(low) .+ Int.(high) .<< 32,
        Vector{Float64}(read(h["MassTable"]))
    end
    file = _offsets_file(s)
    starts =
        isfile(file) ? _read_particle_starts_from_offsets(file) :
        _read_particle_starts_from_headers(s, nfiles)
    checked = map(eachindex(totals)) do t
        _checked_starts(starts[t, :], nfiles, totals[t], "particles of type $(t - 1)", s)
    end
    return ParticleInfo(checked, masses)
end

_read_particle_starts_from_offsets(file) =
    h5open(f -> Matrix{Int}(read(f["FileOffsets/SnapByType"]::HDF5.Dataset)), file, "r")

# The headers give the same numbers as the offsets file, but this opens all files of the snapshot.
function _read_particle_starts_from_headers(s::IllustrisSnapshot, nfiles::Int)
    numbers = map(0:(nfiles - 1)) do i
        h5open(f -> Vector{Int}(read(attributes(f["Header"])["NumPart_ThisFile"])), _file(s.snapbase, i), "r")
    end
    starts = zeros(Int, length(first(numbers)), nfiles)
    for i in 2:nfiles
        starts[:, i] = starts[:, i - 1] .+ numbers[i - 1]
    end
    return starts
end


# The properties `props` of a particle type to read from the snapshot. `propfields` are their fields, and `fields` the
# ones to read, without the masses if all particles of the type have the mass `mass` in the header. `wind` is whether
# the wind particles or the stars of the type in the files are requested, or `nothing` for all particles.
struct ParticleRequest
    type::Symbol
    group::String
    index::Int
    props::Vector{Symbol}
    propfields::Vector{String}
    fields::Vector{String}
    mass::Union{Nothing,Float64}
    wind::Union{Nothing,Bool}
end

_particle_config(s::IllustrisSnapshot) = _property_config(s, AbstractParticles)

# The name of the particle type in the files and its index. For the wind particles, they are those of the stars.
function _file_type(s::IllustrisSnapshot, type::Symbol)
    config = CosmoReaderBase.get_config(get_simulation(s))
    # the types in the files, without :wind
    types = config.particle_types
    # the types that can be read, with :wind
    type in CosmoReaderBase.particle_types(config) || throw(
        ArgumentError(
            "the particle type :$type is not in the config of the simulation, whose particle types are " *
            join(repr.(CosmoReaderBase.particle_types(config)), ", "),
        ),
    )
    filetype = type === _WIND ? particleidentifier(types, _STARS) : type
    return types[filetype], particleindex(types, filetype)
end

function ParticleRequest(s::IllustrisSnapshot, type::Symbol, props)
    props isa AbstractVector{Symbol} || throw(
        ArgumentError(
            "the properties of a particle type have to be a vector of Symbols, e.g., :gas => [:pos], but the ones " *
            "of :$type are $(repr(props))",
        ),
    )
    group, index = _file_type(s, type)
    c = _particle_config(s)
    propvec = _vector(Symbol, props)
    propfields = String[_field(c, prop) for prop in propvec]
    fields = unique(propfields)
    tablemass = _particle_info(s).masses[index]
    mass = "Masses" in fields && !iszero(tablemass) ? tablemass : nothing
    isnothing(mass) || filter!(!=("Masses"), fields)
    wind = group == _STARS ? type === _WIND : nothing
    return ParticleRequest(type, group, index, propvec, propfields, fields, mass, wind)
end

function _particle_requests(s::IllustrisSnapshot, typeprops)
    allunique(first(typeprop) for typeprop in typeprops) ||
        throw(ArgumentError("a particle type appears more than once in the types $(repr(first.(typeprops)))"))
    return ParticleRequest[ParticleRequest(s, type, props) for (type, props) in _vector(Any, typeprops)]
end

_starts(s::IllustrisSnapshot, r::ParticleRequest) = _particle_info(s).starts[r.index]

# The values of the fields of each request and the numbers of particles. `read` returns them for requests of all particles
# of a type in the files. Stars and wind particles are read together, with the formation times that tell them apart.
function _read_requests(read, s::IllustrisSnapshot, requests)
    both = findall(r -> !isnothing(r.wind), requests)
    isempty(both) && return read(requests)
    r = requests[first(both)]
    fields = union((requests[k].fields for k in both)...)
    # the formation times are not needed without particles, in which case the simulation might not have them
    iszero(last(_starts(s, r))) || union!(fields, (_FORMATION_TIME,))
    merged = ParticleRequest(r.type, r.group, r.index, Symbol[], String[], fields, nothing, nothing)
    others = setdiff(eachindex(requests), both)
    readvals, readnumbers = read([requests[others]; merged])

    vals = Vector{Dict{String,Any}}(undef, length(requests))
    numbers = zeros(Int, length(requests))
    vals[others] = readvals[1:(end - 1)]
    numbers[others] = readnumbers[1:(end - 1)]
    v, n = last(readvals), last(readnumbers)
    iswind = iszero(n) ? falses(0) : v[_FORMATION_TIME] .<= 0
    for k in both
        inds = findall(==(requests[k].wind), iswind)
        numbers[k] = length(inds)
        # the values are only copied if a part of them is selected
        keep = !iszero(n) && length(inds) == n
        vals[k] = Dict{String,Any}(
            field => keep ? v[field] : _select(v[field], inds) for field in requests[k].fields
        )
    end
    return vals, numbers
end

# The dataset `field` of the particles in the file `f`, which has `n` particles of the type.
function _dataset(f, s::IllustrisSnapshot, r::ParticleRequest, field, n)
    g = f[r.group]::HDF5.Group
    haskey(g, field) ||
        throw(ArgumentError("the $(repr(r.type)) particles of $s do not have the field $field"))
    dset = g[field]::HDF5.Dataset
    size(dset)[end] == n || throw(
        DimensionMismatch(
            "the field $field has $(size(dset)[end]) instead of $n $(repr(r.type)) particles in the file " *
            HDF5.filename(f),
        ),
    )
    return dset
end

# Empty values of the field with the type and rows of its dataset. If the snapshot has no particles of the type, the
# dataset is taken from the last snapshot. The values are kept, since many halos have, e.g., no stars.
function _empty_field(s::IllustrisSnapshot, r::ParticleRequest, field)
    vals = _cached!(_cache(get_simulation(s)).emptyfields, (s.id, r.group, field)) do
        with = iszero(last(_starts(s, r))) ? get_last_snapshot(get_simulation(s); forcesnap=true) : s
        starts = _starts(with, r)
        n = last(starts)
        iszero(n) && throw(
            ArgumentError(
                "$s has no $(repr(r.type)) particles, and neither has $with, from which to get the type of the " *
                "field $field",
            ),
        )
        i = searchsortedlast(starts, n - 1)
        h5open(
            f -> _read_range(_dataset(f, with, r, field, n - starts[i]), 1:0),
            _file(with.snapbase, i - 1),
            "r",
        )
    end
    return copy(vals)
end

# The values and numbers of `_read_ranges` for the particles of each request in all of its ranges `ranges`, in their order.
function _read_joined_ranges(s::IllustrisSnapshot, requests, ranges)
    # the files are opened once for all ranges
    owners = [k for k in eachindex(requests, ranges) for _ in ranges[k]]
    vals, numbers = _read_ranges(s, requests[owners], UnitRange{Int}[range for rs in ranges for range in rs])
    joined = map(eachindex(requests)) do k
        inds = findall(==(k), owners)
        length(inds) == 1 && return vals[only(inds)]
        Dict{String,Any}(field => _join([vals[i][field] for i in inds]) for field in requests[k].fields)
    end
    return joined, [sum(numbers[owners .== k]) for k in eachindex(requests)]
end

# The values of the fields of each request and the numbers of particles, for the particles in `ranges`, the 1-based ranges
# in the snapshot.
function _read_ranges(s::IllustrisSnapshot, requests, ranges)
    vals = [Dict{String,Any}() for _ in requests]
    for i in 1:_number_of_files(s)
        # the particles in the file
        fileranges = map(requests, ranges) do r, range
            starts = _starts(s, r)
            isempty(r.fields) ? (1:0) : intersect(range, (starts[i] + 1):starts[i + 1])
        end
        all(isempty, fileranges) && continue
        h5open(_file(s.snapbase, i - 1), "r") do f
            for (r, range, filerange, v) in zip(requests, ranges, fileranges, vals)
                isempty(filerange) && continue
                starts = _starts(s, r)
                n = starts[i + 1] - starts[i]
                for field in r.fields
                    dset = _dataset(f, s, r, field, n)
                    dest = get!(() -> _values_array(dset, length(range)), v, field)
                    _read_into!(dest, filerange .- (first(range) - 1), dset, filerange .- starts[i])
                end
            end
        end
    end
    for (r, range, v) in zip(requests, ranges, vals), field in r.fields
        isempty(range) && (v[field] = _empty_field(s, r, field))
    end
    return vals, length.(ranges)
end

# The values and numbers of `_read_ranges` for all particles in the files with the 0-based numbers `files`, in their order.
function _read_files(s::IllustrisSnapshot, requests, files)
    # consecutive files are read together into the same arrays
    firsts = [k for k in eachindex(files) if k == firstindex(files) || files[k] != files[k - 1] + 1]
    lasts = [firsts[2:end] .- 1; lastindex(files)]
    parts = map(firsts, lasts) do k, l
        ranges = map(requests) do r
            starts = _starts(s, r)
            (starts[files[k] + 1] + 1):starts[files[l] + 2]
        end
        _read_ranges(s, requests, ranges)
    end
    length(parts) == 1 && return only(parts)
    vals = map(eachindex(requests)) do i
        Dict{String,Any}(field => _join([v[i][field] for (v, _) in parts]) for field in requests[i].fields)
    end
    return vals, sum(last, parts)
end

# The 0-based numbers of the files that the keyword argument `files` selects.
_file_numbers(s::IllustrisSnapshot, ::Nothing) = 0:(_number_of_files(s) - 1)
function _file_numbers(s::IllustrisSnapshot, files)
    nfiles = _number_of_files(s)
    isnumber(n) = n isa Integer && !(n isa Bool)
    numbers = isnumber(files) ? (0:(Int(min(files, nfiles)) - 1)) : files isa Bool ? [files] : collect(files)
    all(isnumber, numbers) || throw(
        ArgumentError(
            "the keyword argument files has to be an integer or a collection of integers, but is $(repr(files))",
        ),
    )
    isempty(numbers) && throw(ArgumentError("the keyword argument files selects no files of $s"))
    allunique(numbers) ||
        throw(ArgumentError("the keyword argument files selects a file more than once: $(repr(files))"))
    all(in(0:(nfiles - 1)), numbers) || throw(
        ArgumentError(
            "the keyword argument files selects the files $(repr(files)), but $s has the files 0 to $(nfiles - 1)",
        ),
    )
    # the particles of a set are read in the order of the files
    return files isa AbstractSet ? sort!(numbers) : vec(numbers)
end

_number_of_files(s::IllustrisSnapshot) = length(first(_particle_info(s).starts)) - 1

# The values of the fields of each request and the numbers of particles, for the particles that `select` returns as the
# indices in the values of `selectfield` in a file. This opens all files with particles of the types.
function _read_selected(select, s::IllustrisSnapshot, requests, selectfield)
    chunks = [Dict{String,Vector{Any}}(field => [] for field in r.fields) for r in requests]
    numbers = zeros(Int, length(requests))
    for i in 1:_number_of_files(s)
        ns = map(r -> _starts(s, r)[i + 1] - _starts(s, r)[i], requests)
        all(iszero, ns) && continue
        h5open(_file(s.snapbase, i - 1), "r") do f
            for (k, r) in pairs(requests)
                iszero(ns[k]) && continue
                selectvals = read(_dataset(f, s, r, selectfield, ns[k]))
                inds = select(selectvals)
                isempty(inds) && continue
                numbers[k] += length(inds)
                span = first(inds):last(inds)
                for field in r.fields
                    val = if field == selectfield
                        _select(selectvals, inds)
                    else
                        _select(_read_range(_dataset(f, s, r, field, ns[k]), span), inds .- (first(span) - 1))
                    end
                    push!(chunks[k][field], val)
                end
            end
        end
    end
    vals = map(requests, chunks) do r, c
        Dict{String,Any}(
            field =>
                isempty(c[field]) ? _empty_field(s, r, field) :
                _join(identity.(c[field])::AbstractVector{<:AbstractArray}) for field in r.fields
        )
    end
    return vals, numbers
end

_select(vals::AbstractVector, inds) = vals[inds]
_select(vals::AbstractMatrix, inds) = vals[:, inds]
_join(vals::AbstractVector{<:AbstractVector}) = reduce(vcat, vals)
_join(vals::AbstractVector{<:AbstractMatrix}) = reduce(hcat, vals)

# The collection of the particles with the values `vals` of the fields and the numbers of particles `numbers`.
function _particle_collection(s::IllustrisSnapshot, requests, vals, numbers; units::Symbol, unitful::Bool)
    c = _particle_config(s)
    pc = SimulationParticleCollection(s)
    for (r, v, n) in zip(requests, vals, numbers)
        p = Particles(r.type)
        hasmass = !isnothing(r.mass)
        inds = findall(field -> !(hasmass && field == "Masses"), r.propfields)
        _set_props!(p, r.props[inds], r.propfields[inds], v, c, s; units, unitful)
        if hasmass
            for prop in r.props[findall(==("Masses"), r.propfields)]
                mass = CosmoReaderBase.convert_sim_to(
                    r.mass,
                    prop,
                    c.units,
                    _snapparams(s);
                    propexp=c.dist_exponents,
                    units,
                    unitful,
                )
                p[prop] = Fill(mass, n)
            end
        end
        pc[r.type] = p
    end
    return CosmoReaderBase.record_units!(pc, units, unitful)
end


"""
    CosmoReaderBase.read_particles(
        s::IllustrisSnapshot,
        typeprops::AbstractVector{<:Union{Tuple,Pair}};
        files=nothing,
        units::Symbol=:physical,
        unitful::Bool=false,
    )

Reads the properties of the particle types of `typeprops`, a vector of pairs of a particle type and its properties,
as defined by [`read_particles`](@extref CosmoReaderBase.read_particles). The keyword argument `files` restricts the
reading to some of the files of the snapshot, e.g., to try out code on a large simulation.

A particle type without particles in the snapshot, or in the files of `files`, has empty arrays of the requested
properties.

# Keyword arguments
- `files=nothing`: which of the files `.0.hdf5`, `.1.hdf5`, … of the snapshot to read. An integer `n` reads the first
  `n` files (all files if there are fewer). A collection of distinct integers reads the files with these numbers, in
  ascending order for a set. Only the methods that read whole snapshots take `files`: this one,
  `read_particles(s; files)`, and `read_particles(s, type; files)`.
- `units::Symbol=:physical`, `unitful::Bool=false`: as defined by
  [`read_particles`](@extref CosmoReaderBase.read_particles)

# Examples
```jldoctest
julia> s = get_snapshot(sim, 99);

julia> length(read_particles(s, [:gas => [:id]]).gas.id)
35

julia> length(read_particles(s, [:gas => [:id]]; files=1).gas.id)
15
```
"""
function CosmoReaderBase.read_particles(
    s::IllustrisSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}};
    files=nothing,
    units::Symbol=:physical,
    unitful::Bool=false,
)
    CosmoReaderBase.assert_unit_type(units)
    requests = _particle_requests(s, typeprops)
    filenumbers = _file_numbers(s, files)
    vals, numbers = _read_requests(s, requests) do rs
        _read_files(s, rs, filenumbers)
    end
    return _particle_collection(s, requests, vals, numbers; units, unitful)
end

function CosmoReaderBase.read_particles(s::IllustrisSnapshot, type::Symbol; kwargs...)
    _file_type(s, type)
    return _read_all_properties(s, [type]; kwargs...)
end

CosmoReaderBase.read_particles(s::IllustrisSnapshot; kwargs...) = _read_all_properties(
    s,
    CosmoReaderBase.particle_types(CosmoReaderBase.get_config(get_simulation(s)));
    kwargs...,
)

# Types without particles in the snapshot are returned without properties.
_read_all_properties(s::IllustrisSnapshot, types; kwargs...) =
    read_particles(s, [type => _available_props(s, type) for type in types]; kwargs...)

# The properties of the config that the particles of the type have in the files, and the mass if the header has it.
function _available_props(s::IllustrisSnapshot, type::Symbol)
    r = ParticleRequest(s, type, Symbol[])
    info = _particle_info(s)
    starts = info.starts[r.index]
    n = last(starts)
    iszero(n) && return Symbol[]
    fields =
        h5open(f -> keys(f[r.group]::HDF5.Group), _file(s.snapbase, searchsortedlast(starts, n - 1) - 1), "r")
    iszero(info.masses[r.index]) || push!(fields, "Masses")
    c = _particle_config(s)
    return Symbol[propertyidentifier(c, field) for field in fields if hasname(c, field)]
end

function CosmoReaderBase.read_particles(
    s::IllustrisSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    ids::AbstractVector;
    units::Symbol=:physical,
    unitful::Bool=false,
)
    CosmoReaderBase.assert_unit_type(units)
    idset = _id_set(ids)
    requests = _particle_requests(s, typeprops)
    idfield = _particle_config(s)[:id]
    vals, numbers = _read_requests(s, requests) do rs
        _read_selected(fileids -> findall(in(idset), fileids), s, rs, idfield)
    end
    return _particle_collection(s, requests, vals, numbers; units, unitful)
end

function _id_set(ids)
    for id in ids
        id isa Integer && !(id isa Bool) ||
            throw(ArgumentError("the IDs of the particles have to be integers, but one is $(repr(id))"))
    end
    return Set(ids)
end

"""
    IllustrisReader.read_tracers(
        s::IllustrisSnapshot,
        props::AbstractVector{Symbol},
        parentids::AbstractVector;
        units::Symbol=:physical,
        unitful::Bool=false,
    )
    IllustrisReader.read_tracers(halo, props::AbstractVector{Symbol}; units::Symbol=:physical, unitful::Bool=false)

Reads the properties `props` of the tracers whose parents, the particles that hold them, have the IDs `parentids` or are
in `halo`, a `Halo` or `Subhalo`. The tracers are returned in the order of the files as `Particles` of the type
`:tracers`. They are not added to `halo`, which `halo.tracers = IllustrisReader.read_tracers(halo, props)` does.

This reads the parent IDs of all tracers in the snapshot, but keeps only those of one file in memory at a time. For the
tracers of several halos, pass the particle IDs of all of them in one call, so that the files are read only once. The
IDs of dark matter particles, which `read_particle_ids` includes, are not needed, since these hold no tracers.

The keyword arguments are those of [`read_particles`](@extref CosmoReaderBase.read_particles).

# Examples
```jldoctest
julia> s = get_snapshot(sim, 99);

julia> IllustrisReader.read_tracers(s, [:TracerID], [2, 5]).TracerID
2-element Vector{UInt64}:
 0x0000000000000bba
 0x0000000000000bbd

julia> length(IllustrisReader.read_tracers(Halo(s, 0), [:TracerID]).TracerID)
2
```
"""
function read_tracers(
    s::IllustrisSnapshot,
    props::AbstractVector{Symbol},
    parentids::AbstractVector;
    units::Symbol=:physical,
    unitful::Bool=false,
)
    CosmoReaderBase.assert_unit_type(units)
    idset = _id_set(parentids)
    requests = [ParticleRequest(s, :tracers, props)]
    vals, numbers = _read_selected(fileids -> findall(in(idset), fileids), s, requests, _PARENT_ID)
    return _particle_collection(s, requests, vals, numbers; units, unitful)[:tracers]::Particles
end

read_tracers(
    halo::_HaloOrSubhalo,
    props::AbstractVector{Symbol};
    units::Symbol=:physical,
    unitful::Bool=false,
) = read_tracers(get_snapshot(halo), props, _read_ids(in(_PARENT_INDICES), halo); units, unitful)

function CosmoReaderBase.read_particles_in_cuboid(
    s::IllustrisSnapshot,
    typeprops::AbstractVector{<:Union{Tuple,Pair}},
    lowerleft::AbstractArray,
    upperright::AbstractArray;
    units::Symbol=:physical,
    unitful::Bool=false,
    shift_to_center::Bool=false,
)
    CosmoReaderBase.assert_unit_type(units)
    Base.require_one_based_indexing(lowerleft, upperright)
    length(lowerleft) == length(upperright) == 3 || throw(
        DimensionMismatch(
            "the corners of the cuboid have to have 3 coordinates, but have $(length(lowerleft)) and " *
            "$(length(upperright))",
        ),
    )
    CosmoReaderBase.assert_pos_of_unit_type(lowerleft, units, unitful)
    CosmoReaderBase.assert_pos_of_unit_type(upperright, units, unitful)
    all(lowerleft .<= upperright) || throw(
        ArgumentError(
            "the lower left corner $lowerleft of the cuboid has to be at most the upper right corner $upperright",
        ),
    )

    c = _particle_config(s)
    tosim(corner) = Float64.(
        CosmoReaderBase.convert_to_sim(
            corner,
            :pos,
            c.units,
            _snapparams(s);
            propexp=c.dist_exponents,
            units,
        ),
    )
    lower, upper = tosim(lowerleft), tosim(upperright)
    boxsize = _params(s).boxsize
    center = (lower .+ upper) ./ 2
    # the periodic translation moves the positions in the box by at most one box length
    all(x -> -boxsize / 2 <= x <= 3boxsize / 2, center) || throw(
        ArgumentError(
            "the center of the cuboid from $lowerleft to $upperright is more than half a box length outside of the box",
        ),
    )
    posfield = c[:pos]
    requests = _particle_requests(s, typeprops)
    vals, numbers = _read_requests(s, requests) do rs
        _read_selected(pos -> _inds_in_cuboid(pos, lower, upper, boxsize), s, rs, posfield)
    end
    # the positions are translated in the arrays of the fields, since several identifiers of a field share its array
    translate_pos! = shift_to_center ? translate_periodic_to_center! : translate_periodic!
    for v in vals
        haskey(v, posfield) && translate_pos!(Particles(:all, :pos => v[posfield]), center, boxsize)
    end
    return _particle_collection(s, requests, vals, numbers; units, unitful)
end

# The indices of the positions `pos` of which a periodic image is in the cuboid.
_inds_in_cuboid(pos::AbstractMatrix, lower, upper, boxsize) = findall(axes(pos, 2)) do j
    all(d -> mod(pos[d, j] - lower[d], boxsize) <= upper[d] - lower[d], axes(pos, 1))
end


# The 1-based ranges of the particles of the halo in the snapshot, by particle type.
function _particle_ranges(halo::_HaloOrSubhalo)
    s = get_snapshot(halo)
    H = _halo_type(halo)
    group = _group(H)
    catalogstarts = _starts(s, H)
    i, ind = _file_index(halo, catalogstarts)
    field = group * "LenType"
    numbers = _blockwise_value(s, _file(s.subbase, i - 1), "$group/$field", ind) do f
        _dataset(f, s, H, field, catalogstarts[i + 1] - catalogstarts[i])
    end
    starts = _offsets_value(s, "$group/SnapByType", halo.id)
    info = _particle_info(s)
    return map(eachindex(info.starts, starts, numbers)) do t
        range = (Int(starts[t]) + 1):(Int(starts[t]) + Int(numbers[t]))
        isempty(range) ||
            (first(range) >= 1 && last(range) <= last(info.starts[t])) ||
            throw(
                ArgumentError(
                    "the particles $range of type $(t - 1) of the $(_kind(H)) $(halo.id) are not among " *
                    "the $(last(info.starts[t])) particles of $s",
                ),
            )
        return range
    end
end

# The 1-based ranges of the tracers of the halo in the snapshot, by the type of their parent particles.
#
# Only the last snapshot of TNG-Cluster orders the tracers by halo. The files with the number `i` of its group catalog and
# of the snapshot belong to the same zoom-in simulation. The tracers in the file are those of all gas cells in halos, then
# of the stars, then of the black holes, each ordered by halo. The offsets in the group catalogs count the tracers of each
# type of parents through all files, so the ones of the first halo in the file are subtracted.
function _tracer_ranges(halo::_HaloOrSubhalo)
    s = get_snapshot(halo)
    i, ind = _file_index(halo, _starts(s, _halo_type(halo)))
    lens, offsets, filestarts, filenumbers = _read_tracer_offsets(s, _halo_type(halo), i, ind)
    starts = _particle_info(s).starts[_TRACERS_INDEX]
    ntracers = starts[i + 1] - starts[i]
    sum(filenumbers) == ntracers || throw(
        ArgumentError(
            "the group catalog file $(i - 1) of $s has $(sum(filenumbers)) tracers in halos, but the snapshot file " *
            "with this number has $ntracers tracers",
        ),
    )
    groupstarts = starts[i] .+ cumsum(filenumbers) .- filenumbers
    return map(
        groupstarts,
        offsets,
        filestarts,
        lens,
        filenumbers,
    ) do groupstart, offset, filestart, len, number
        first = offset - filestart
        iszero(len) ||
            (len > 0 && first >= 0 && first + len <= number) ||
            throw(
                ArgumentError(
                    "the tracers $(first + 1):$(first + len) of the $(_kind(_halo_type(halo))) $(halo.id) are not " *
                    "among the $number tracers with the same type of parents in the group catalog file $(i - 1) of $s",
                ),
            )
        (groupstart + first + 1):(groupstart + first + len)
    end
end

# Reads the numbers and offsets of the tracers from the file `i` of the group catalog, by the type of the parent
# particles: those of the halo or subhalo with the index `ind` in the file, the offsets of the first halo in the file, and
# the numbers of tracers of all halos in the file.
function _read_tracer_offsets(s::IllustrisSnapshot, H::Type, i, ind)
    return h5open(_file(s.subbase, i - 1), "r") do f
        # without this check, the result would be empty, since the group catalogs count no tracers for the halos
        _has_field(f, H, "TracerOffsetType") || throw(
            ArgumentError(
                "the tracers of a halo of $s cannot be read directly, since the files do not order the tracers by " *
                "halo; use IllustrisReader.read_tracers(halo, props), which searches all tracers of the snapshot",
            ),
        )
        column(H, field, k) = Vector{Int}((f["$(_group(H))/$field"]::HDF5.Dataset)[:, k])
        n = size(f["Group/TracerOffsetType"]::HDF5.Dataset, 2)
        filestarts = column(Halo, "TracerOffsetType", 1)
        fileends = column(Halo, "TracerOffsetType", n) .+ column(Halo, "TracerLengthType", n)
        column(H, "TracerLengthType", ind),
        column(H, "TracerOffsetType", ind),
        filestarts,
        fileends .- filestarts
    end
end

CosmoReaderBase.reads_halo_particles(::IllustrisSnapshot) = true

function CosmoReaderBase.read_halo_particles(
    halo::_HaloOrSubhalo,
    typeprops::AbstractVector{<:Union{Tuple,Pair}};
    units::Symbol,
    unitful::Bool,
)
    CosmoReaderBase.assert_unit_type(units)
    s = get_snapshot(halo)
    requests = _particle_requests(s, typeprops)
    tracerranges = any(r -> r.group == _TRACERS, requests) ? _tracer_ranges(halo) : UnitRange{Int}[]
    typeranges = _particle_ranges(halo)
    vals, numbers = _read_requests(s, requests) do rs
        _read_joined_ranges(s, rs, [r.group == _TRACERS ? tracerranges : [typeranges[r.index]] for r in rs])
    end
    return _particle_collection(s, requests, vals, numbers; units, unitful)
end

CosmoReaderBase.read_particle_ids(halo::_HaloOrSubhalo) = _read_ids(!=(_TRACERS_INDEX), halo)

# The IDs of the particles of the halo with the types in the files for whose index `isincluded` is true.
function _read_ids(isincluded, halo::_HaloOrSubhalo)
    s = get_snapshot(halo)
    config = CosmoReaderBase.get_config(get_simulation(s))
    # the types in the files, whose stars include the wind particles
    types = _file_types(config)
    typeranges = _particle_ranges(halo)
    indices = [particleindex(config.particle_types, type) for type in types]
    for t in eachindex(typeranges)
        t in indices ||
            !isincluded(t) ||
            isempty(typeranges[t]) ||
            throw(
                ArgumentError(
                    "$halo has $(length(typeranges[t])) particles of type $(t - 1), which is not in the config of the " *
                    "simulation; TNG-Cluster needs the keyword argument kind=:zoom",
                ),
            )
    end
    requests = ParticleRequest[ParticleRequest(s, type, [:id]) for type in types]
    filter!(r -> isincluded(r.index) && !isempty(typeranges[r.index]), requests)
    vals, _ = _read_ranges(s, requests, UnitRange{Int}[typeranges[r.index] for r in requests])
    ids = [v[only(r.fields)] for (r, v) in zip(requests, vals)]
    return isempty(ids) ? UInt64[] : _join(identity.(ids))
end
