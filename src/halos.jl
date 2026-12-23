# The datasets of the halos and subhalos of a snapshot are split over the files of the group catalog, independently of
# each other, so a halo and its subhalos can be in different files, and files can have no halos or subhalos.

const _HaloOrSubhalo = Union{Halo{<:IllustrisSnapshot},Subhalo{<:IllustrisSnapshot}}

_group(::Type{<:Halo}) = "Group"
_group(::Type{<:Subhalo}) = "Subhalo"
_kind(::Type{<:Halo}) = "halo"
_kind(::Type{<:Subhalo}) = "subhalo"
_halo_type(::Halo) = Halo
_halo_type(::Subhalo) = Subhalo

# The 0-based IDs of the first halo in each file of the group catalog, followed by the number of halos.
_starts(c::CatalogStarts, ::Type{<:Halo}) = c.halos
_starts(c::CatalogStarts, ::Type{<:Subhalo}) = c.subhalos
_starts(s::IllustrisSnapshot, H::Type) = _starts(_catalog_starts(s), H)

_catalog_starts(s::IllustrisSnapshot) =
    _cached!(() -> _read_catalog_starts(s), _cache(get_simulation(s)).catalogs, s.id)

function _read_catalog_starts(s::IllustrisSnapshot)
    has_subdata(s) || throw(ArgumentError("$s has no group catalog"))
    nfiles, nhalos, nsubhalos = h5open(_file(s.subbase, 0), "r") do f
        h = attributes(f["Header"])
        Int(read(h["NumFiles"])), Int(read(h["Ngroups_Total"])), Int(read(h["Nsubgroups_Total"]))
    end
    file = _offsets_file(s)
    halos, subhalos = isfile(file) ? _read_starts_from_offsets(file) : _read_starts_from_headers(s, nfiles)
    return CatalogStarts(
        _checked_starts(halos, nfiles, nhalos, "halos", s),
        _checked_starts(subhalos, nfiles, nsubhalos, "subhalos", s),
    )
end

_offsets_file(s::IllustrisSnapshot) = joinpath(
    CosmoReaderBase.get_dir(get_simulation(s)),
    "postprocessing",
    "offsets",
    "offsets_$(lpad(s.id, 3, '0')).hdf5",
)

_read_starts_from_offsets(file) = h5open(file, "r") do f
    starts(name) = Vector{Int}(read(f["FileOffsets/$name"]::HDF5.Dataset))
    starts("Group"), starts("Subhalo")
end

# The headers give the same numbers as the offsets file, but this opens all files of the group catalog.
function _read_starts_from_headers(s::IllustrisSnapshot, nfiles)
    halos, subhalos = zeros(Int, nfiles), zeros(Int, nfiles)
    nhalos = nsubhalos = 0
    for i in 1:nfiles
        halos[i], subhalos[i] = nhalos, nsubhalos
        h5open(_file(s.subbase, i - 1), "r") do f
            h = attributes(f["Header"])
            nhalos += Int(read(h["Ngroups_ThisFile"]))
            nsubhalos += Int(read(h["Nsubgroups_ThisFile"]))
        end
    end
    return halos, subhalos
end

function _checked_starts(starts, nfiles, total, what, s)
    length(starts) == nfiles || throw(
        DimensionMismatch(
            "the offsets of the $what of $s are for $(length(starts)) files, but there are $nfiles files with them",
        ),
    )
    push!(starts, total)
    iszero(first(starts)) && issorted(starts) ||
        throw(ArgumentError("the offsets of the $what of $s do not match its $total $what"))
    return starts
end


function _check_id(id, total, H::Type, s::IllustrisSnapshot)
    id isa Integer && !(id isa Bool) ||
        throw(ArgumentError("the ID of a $(_kind(H)) has to be an integer, but is $(repr(id))"))
    0 <= id < total ||
        throw(ArgumentError("the $(_kind(H)) ID $id is outside of the IDs 0:$(total - 1) of $s"))
    return nothing
end

# The index of the file of the group catalog with the halo, and the 1-based index of the halo in it, where `starts` are the
# IDs of the first halo in each file.
function _file_index(halo::_HaloOrSubhalo, starts)
    _check_id(halo.id, last(starts), _halo_type(halo), get_snapshot(halo))
    i = searchsortedlast(starts, halo.id)
    return i, halo.id - starts[i] + 1
end

# A copy of the values as a `Vector`, whose indices start at 1 for all indices of `vals`.
_vector(T::Type, vals::AbstractVector) = copyto!(Vector{T}(undef, length(vals)), vals)

# The field of the group catalog with the property `prop`.
function _field(c::PropertyConfig, prop::Symbol)
    haskey(c, prop) || throw(
        ArgumentError(
            "the property :$prop is not in the config of the simulation; if the files have it, add it with " *
            "ConfigManager.add_property! or ConfigManager.add_identifier!",
        ),
    )
    return c[prop]
end

_property_config(s::IllustrisSnapshot, H::Type) =
    _property_config(CosmoReaderBase.get_config(get_simulation(s)), H)

_has_field(f, H::Type, field) = haskey(f, _group(H)) && haskey(f[_group(H)]::HDF5.Group, field)

# The dataset `field` in the file `f` of the group catalog, which has `n` halos.
function _dataset(f, s::IllustrisSnapshot, H::Type, field, n)
    _has_field(f, H, field) ||
        throw(ArgumentError("the $(_kind(H))s in the group catalog of $s do not have the field $field"))
    dset = (f[_group(H)]::HDF5.Group)[field]::HDF5.Dataset
    size(dset)[end] == n || throw(
        DimensionMismatch(
            "the field $field has $(size(dset)[end]) instead of $n $(_kind(H))s in the file $(HDF5.filename(f))",
        ),
    )
    return dset
end

_read_range(dset, range) = ndims(dset) == 1 ? dset[range] : dset[:, range]

# An uninitialized array for the values of `n` halos or particles in datasets like `dset`.
_values_array(dset, n) = Array{eltype(dset)}(undef, Base.front(size(dset))..., n)

# A field has to have the same type `T` in all files, since its values would otherwise be converted.
_check_type(dset, T::Type) =
    eltype(dset) == T || throw(
        ArgumentError(
            "the dataset $(HDF5.name(dset)) in $(HDF5.filename(dset)) has the type $(eltype(dset)), not $T",
        ),
    )

# Reads the values in `range` of the dataset into the positions `inds` of `vals`, without a temporary array.
function _read_into!(vals::AbstractArray{T}, inds, dset, range) where {T}
    _check_type(dset, T)
    colons = ntuple(_ -> :, ndims(vals) - 1)
    copyto!(view(vals, colons..., inds), dset, colons..., range)
    return vals
end

# Calls `f(i, range)` for the files with halos, with the index `i` of the file and the 1-based indices `range` of its
# halos in the snapshot.
function _foreach_file(f, starts)
    for i in firstindex(starts):(lastindex(starts) - 1)
        starts[i] == starts[i + 1] || f(i, (starts[i] + 1):starts[i + 1])
    end
    return nothing
end

# The values of the fields of all halos in simulation units.
function _read_fields(s::IllustrisSnapshot, H::Type, fields, ::Nothing)
    starts = _starts(s, H)
    n = last(starts)
    iszero(n) && return _empty_fields(s, H, fields)
    vals = Vector{Any}(undef, length(fields))
    isempty(fields) && return vals
    _foreach_file(starts) do i, range
        h5open(_file(s.subbase, i - 1), "r") do f
            for (j, field) in pairs(fields)
                dset = _dataset(f, s, H, field, length(range))
                isassigned(vals, j) || (vals[j] = _values_array(dset, n))
                _read_into!(vals[j], range, dset, 1:length(range))
            end
        end
    end
    return vals
end

# The values of the fields of the halos with the 0-based IDs `ids`, which can be unsorted and repeated, in their order.
function _read_fields(s::IllustrisSnapshot, H::Type, fields, ids::AbstractVector{Int})
    isempty(ids) && return _empty_fields(s, H, fields)
    vals = Vector{Any}(undef, length(fields))
    isempty(fields) && return vals
    starts = _starts(s, H)
    order = sortperm(ids)
    sortedids = ids[order]
    k = firstindex(sortedids)
    while k <= lastindex(sortedids)
        i = searchsortedlast(starts, sortedids[k])
        # the halos sortedids[k:l] are in the file i, and are read with the ones between them
        l = searchsortedlast(sortedids, starts[i + 1] - 1)
        inds = (sortedids[k]:sortedids[l]) .- (starts[i] - 1)
        selected = sortedids[k:l] .- (sortedids[k] - 1)
        h5open(_file(s.subbase, i - 1), "r") do f
            for (j, field) in pairs(fields)
                dset = _dataset(f, s, H, field, starts[i + 1] - starts[i])
                filevals = _read_range(dset, inds)
                isassigned(vals, j) || (vals[j] = _similar(filevals, length(ids)))
                _check_type(dset, eltype(vals[j]))
                _copy_values!(vals[j], order[k:l], filevals, selected)
            end
        end
        k = l + 1
    end
    return vals
end

# Empty values of the fields with the types and rows of the datasets. A group catalog without halos does not have the
# datasets, so they are taken from the last snapshot in that case.
function _empty_fields(s::IllustrisSnapshot, H::Type, fields)
    isempty(fields) && return Any[]
    iszero(last(_starts(s, H))) && (s = get_last_snapshot(get_simulation(s); forcesub=true))
    starts = _starts(s, H)
    n = last(starts)
    iszero(n) && throw(ArgumentError("there are no $(_kind(H))s from which to get the types of the fields"))
    i = searchsortedlast(starts, n - 1)
    return h5open(_file(s.subbase, i - 1), "r") do f
        Any[_read_range(_dataset(f, s, H, field, n - starts[i]), 1:0) for field in fields]
    end
end

# An array like `vals` for `n` halos.
_similar(vals, n) = similar(vals, (Base.front(size(vals))..., n))

_copy_values!(vals::AbstractVector, inds, filevals, fileinds) = (vals[inds]=view(filevals, fileinds); vals)
_copy_values!(vals::AbstractMatrix, inds, filevals, fileinds) =
    (vals[:, inds]=view(filevals, :, fileinds); vals)


# The values of the fields of one halo in simulation units.
function _read_fields(halo::_HaloOrSubhalo, fields)
    s = get_snapshot(halo)
    H = _halo_type(halo)
    starts = _starts(s, H)
    i, ind = _file_index(halo, starts)
    return h5open(_file(s.subbase, i - 1), "r") do f
        map(fields) do field
            dset = _dataset(f, s, H, field, starts[i + 1] - starts[i])
            ndims(dset) == 1 ? dset[ind] : dset[:, ind]
        end
    end
end

# The value of the 1-based index `i` in the dataset `path` of the file, or its column if it has several values. The values
# around it are kept in memory, so that a loop over many halos does not open the file for each of them. `get_dataset`
# returns the dataset from the open file.
function _blockwise_value(get_dataset, s::IllustrisSnapshot, file, path, i)
    c = _cache(get_simulation(s)).haloblocks
    k, j = divrem(i - 1, c.nrows)
    block = _cached!(c, (file, path, k)) do
        isfile(file) || throw(
            ArgumentError("the particles and merger trees of single halos of $s require the file $file"),
        )
        h5open(file, "r") do f
            dset = get_dataset(f)
            n = size(dset)[end]
            i <= n ||
                throw(DimensionMismatch("the dataset $path in $file has only $n values, but needs $i"))
            _read_range(dset, (k * c.nrows + 1):min((k + 1) * c.nrows, n))
        end
    end
    return ndims(block) == 1 ? block[j + 1] : block[:, j + 1]
end

# The value of the halo or subhalo with the ID `id` in the dataset `path` of the offsets file.
function _offsets_value(s::IllustrisSnapshot, path, id)
    file = _offsets_file(s)
    return _blockwise_value(s, file, path, id + 1) do f
        haskey(f, path) || throw(ArgumentError("the offsets file $file does not have the dataset $path"))
        f[path]::HDF5.Dataset
    end
end

function CosmoReaderBase.read_prop_simunits(halo::_HaloOrSubhalo, prop::Symbol)
    c = _property_config(get_snapshot(halo), _halo_type(halo))
    val = only(_read_fields(halo, (_field(c, prop),)))
    return _with_rownames(val, c, prop)
end

function _with_rownames(val, c::PropertyConfig, prop)
    rownames = get(c.rownames, prop, nothing)
    isnothing(rownames) && return val
    size(val, 1) == length(rownames) || throw(
        DimensionMismatch(
            "the field $(c[prop]) has $(size(val, 1)) values for each particle or halo, but the config of the " *
            "simulation has $(length(rownames)) row names for them; an original Illustris simulation needs the " *
            "keyword argument kind=:illustris",
        ),
    )
    return NamedRowArray(val, rownames)
end

function CosmoReaderBase.convert_halo_prop(
    val,
    prop::Symbol,
    halo::_HaloOrSubhalo;
    units::Symbol,
    unitful::Bool,
)
    s = get_snapshot(halo)
    c = _property_config(s, _halo_type(halo))
    propexp = c.dist_exponents
    return CosmoReaderBase.convert_sim_to(val, prop, c.units, _snapparams(s); propexp, units, unitful)
end

function CosmoReaderBase.has_prop(halo::_HaloOrSubhalo, prop::Symbol)
    s = get_snapshot(halo)
    H = _halo_type(halo)
    i, _ = _file_index(halo, _starts(s, H))
    c = _property_config(s, H)
    haskey(c, prop) || return false
    file = _file(s.subbase, i - 1)
    return h5open(f -> _has_field(f, H, c[prop]), file, "r")
end


# The IDs of the subhalos of the halo, which are consecutive with the main subhalo first.
function _subhalo_ids(halo::Halo{<:IllustrisSnapshot})
    # GroupFirstSub is -1 for halos without subhalos
    first, number = _read_fields(halo, ("GroupFirstSub", "GroupNsubs"))
    return range(Int(first); length=Int(number))
end

CosmoReaderBase.get_subhalos(halo::Halo{<:IllustrisSnapshot}) =
    [Subhalo(get_snapshot(halo), id) for id in _subhalo_ids(halo)]

function CosmoReaderBase.get_main_subhalo(halo::Halo{<:IllustrisSnapshot})
    ids = _subhalo_ids(halo)
    return isempty(ids) ? nothing : Subhalo(get_snapshot(halo), first(ids))
end

CosmoReaderBase.get_halo(subhalo::Subhalo{<:IllustrisSnapshot}) =
    Halo(get_snapshot(subhalo), Int(only(_read_fields(subhalo, ("SubhaloGrNr",)))))

# SubhaloParent is the index of the parent subhalo among the subhalos of the halo. In a few halos of TNG, the main
# subhalo has the second subhalo as its parent, whose parent is the main subhalo. The main subhalo is returned without
# a parent in all halos, so that the parents of these two do not form a loop.
function CosmoReaderBase.get_parent_subhalo(subhalo::Subhalo{<:IllustrisSnapshot})
    haloid, parent = _read_fields(subhalo, ("SubhaloGrNr", "SubhaloParent"))
    s = get_snapshot(subhalo)
    mainid = first(_subhalo_ids(Halo(s, Int(haloid))))
    return subhalo.id == mainid ? nothing : Subhalo(s, mainid + Int(parent))
end


# Reads the properties of all halos or subhalos (`ids === nothing`) or of the ones with the IDs `ids`, in their order.
function _read_halos(
    halos::Union{Halos,Subhalos},
    H::Type,
    props::AbstractVector{Symbol},
    ids::Union{Nothing,AbstractVector};
    units::Symbol,
    unitful::Bool,
)
    CosmoReaderBase.assert_unit_type(units)
    s = get_snapshot(halos)
    c = _property_config(s, H)
    # the IDs are the indices of the halos in the snapshot
    readprops = filter(prop -> prop !== :id, props)
    propfields = String[_field(c, prop) for prop in readprops]
    # a field that is requested under several identifiers is read and converted once
    fields = unique(propfields)

    total = last(_starts(s, H))
    if isnothing(ids)
        vals = _read_fields(s, H, fields, nothing)
        halos[:id] = collect(0:(total - 1))
    else
        foreach(id -> _check_id(id, total, H, s), ids)
        idvals = _vector(Int, ids)
        vals = _read_fields(s, H, fields, idvals)
        halos[:id] = idvals
    end

    return _set_props!(
        halos,
        readprops,
        propfields,
        Dict{String,Any}(zip(fields, vals)),
        c,
        s;
        units,
        unitful,
    )
end

# Sets the properties `props` with the fields `propfields` to the values `vals` of the fields in simulation units, which
# are converted in place. A field with several identifiers in `props` is converted once, and they share its values.
function _set_props!(p, props, propfields, vals, c::PropertyConfig, s::IllustrisSnapshot; units, unitful)
    params = _snapparams(s)
    propexp = c.dist_exponents
    converted = Dict{String,Any}()
    for (prop, field) in zip(props, propfields)
        p[prop] = get!(converted, field) do
            val = CosmoReaderBase.convert_sim_to!(vals[field], prop, c.units, params; propexp, units, unitful)
            return _with_rownames(val, c, prop)
        end
    end
    return p
end

for (f, Hs, H) in ((:read_halos, :Halos, :Halo), (:read_subhalos, :Subhalos, :Subhalo))
    @eval CosmoReaderBase.$f(
        s::IllustrisSnapshot,
        props::AbstractVector{Symbol};
        units::Symbol=:physical,
        unitful::Bool=false,
    ) = _read_halos($Hs(s), $H, props, nothing; units, unitful)

    @eval CosmoReaderBase.$f(
        s::IllustrisSnapshot,
        props::AbstractVector{Symbol},
        ids::AbstractVector;
        units::Symbol=:physical,
        unitful::Bool=false,
    ) = _read_halos($Hs(s), $H, props, ids; units, unitful)
end
