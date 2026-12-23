# The merger trees are stored as rows of nodes in the files of SubLink and LHaloTree. Both also link the subhalos of the
# same halo, so a stored tree connects all subhalos that shared a halo at any time and can have hundreds of millions of
# rows. The links are therefore read in blocks of consecutive rows when they are needed.
#
# SubLink stores the nodes depth-first: a node is followed by its first progenitor and all progenitors of that, then by
# its next progenitor. So a node and all its progenitors are consecutive rows, as is a main branch.

# The names of the files and fields of a type of merger tree. `issublink` is whether it has the format of SubLink:
# - The links are the IDs of the linked nodes, which increase by 1 from row to row. In LHaloTree, they are the 0-based rows
#   in the same tree.
# - The fields are directly in the file. In LHaloTree, each tree has a group in the file.
# - The rows are depth-first, so that a node and all its progenitors can be read as one range.
# `renamed` are the fields with another name than in the group catalogs.
struct TreeFormat
    type::Symbol
    name::String
    files::Regex
    issublink::Bool
    first_progenitor::String
    next_progenitor::String
    descendant::String
    first_in_fof::String
    next_in_fof::String
    subhaloid::String
    renamed::Dict{String,String}
end

const _SUBLINK = TreeFormat(
    :sublink,
    "SubLink",
    r"^tree_extended\.([0-9]+)\.hdf5$",
    true,
    "FirstProgenitorID",
    "NextProgenitorID",
    "DescendantID",
    "FirstSubhaloInFOFGroupID",
    "NextSubhaloInFOFGroupID",
    "SubfindID",
    Dict{String,String}(),
)
# The merger trees that follow the stars and star-forming gas of the subhalos, in the format of SubLink.
const _SUBLINK_GAL = TreeFormat(
    :sublink_gal,
    "SubLink_gal",
    ntuple(i -> getfield(_SUBLINK, i + 2), fieldcount(TreeFormat) - 2)...,
)
const _LHALOTREE = TreeFormat(
    :lhalotree,
    "LHaloTree",
    r"^trees_sf[0-9]+_[0-9]+\.([0-9]+)\.hdf5$",
    false,
    "FirstProgenitor",
    "NextProgenitor",
    "Descendant",
    "FirstHaloInFOFGroup",
    "NextHaloInFOFGroup",
    "SubhaloNumber",
    Dict("SubhaloVmax" => "SubhaloVMax", "SubhaloIDMostbound" => "SubhaloIDMostBound"),
)
const _TREE_FORMATS = (_SUBLINK, _SUBLINK_GAL, _LHALOTREE)

# The links, snapshot IDs, and subhalo IDs of consecutive rows. The links are the 1-based rows of the linked nodes, or 0
# for none.
struct TreeBlock
    first_progenitor::Vector{Int32}
    next_progenitor::Vector{Int32}
    descendant::Vector{Int32}
    first_in_fof::Vector{Int32}
    next_in_fof::Vector{Int32}
    snapshotid::Vector{Int16}
    subhaloid::Vector{Int32}
end

# The blocks of rows that were used last, by the number of the file, the number of the tree in it, and the number of the
# block. Each block is stored with the time of its last use, which counts the uses of all blocks.
mutable struct TreeBlocks
    const nrows::Int
    const maxblocks::Int
    const lock::ReentrantLock
    const blocks::Dict{NTuple{3,Int},Tuple{TreeBlock,Base.RefValue{Int}}}
    time::Int
end

TreeBlocks(nrows, maxblocks) = TreeBlocks(
    nrows,
    maxblocks,
    ReentrantLock(),
    Dict{NTuple{3,Int},Tuple{TreeBlock,Base.RefValue{Int}}}(),
    0,
)

# The number of rows of a block, which takes 26 bytes per row, and the largest number of blocks in memory (436 MB).
const _BLOCK_ROWS = 2^16
const _MAX_BLOCKS = 256

"""
    IllustrisMergerTree <: CosmoReaderBase.AbstractMergerTree{IllustrisSimulation}

Merger tree of an [`IllustrisSimulation`](@ref), returned by
[`get_tree(sim)`](@ref CosmoReaderBase.get_tree(::IllustrisSimulation)). Its nodes are
[`IllustrisMergerTreeNode`](@ref IllustrisReader.IllustrisMergerTreeNode)s.

This type is not exported; it is accessible as `IllustrisReader.IllustrisMergerTree`.
"""
mutable struct IllustrisMergerTree <: CosmoReaderBase.AbstractMergerTree{IllustrisSimulation}
    const simulation::IllustrisSimulation
    const format::TreeFormat
    # the paths of the files by their numbers
    const files::Dict{Int,String}
    const fields::Set{String}
    const config::PropertyConfig{String}
    const blocks::TreeBlocks
    # the 0-based first row of each file among the rows of all files for SubLink
    const starts::Once{Vector{Int}}
    # the parameters of the unit conversions of all snapshots, or `nothing` if they are only in the snapshot headers
    const snapparams::Once{Union{Nothing,Vector{CosmoReaderBase.SnapParams{Float64,Float64}}}}
end

"""
    IllustrisMergerTreeNode <: CosmoReaderBase.AbstractSimulationMergerTreeNode

Node of an [`IllustrisMergerTree`](@ref IllustrisReader.IllustrisMergerTree), which represents a subhalo.

This type is not exported; it is accessible as `IllustrisReader.IllustrisMergerTreeNode`.
"""
struct IllustrisMergerTreeNode <: CosmoReaderBase.AbstractSimulationMergerTreeNode
    tree::IllustrisMergerTree
    # the number of the file, the number of the tree in the file (0 for SubLink), and the 1-based row
    file::Int
    group::Int
    row::Int
end

Base.:(==)(t1::IllustrisMergerTree, t2::IllustrisMergerTree) =
    t1.format.type === t2.format.type && t1.simulation == t2.simulation
Base.hash(t::IllustrisMergerTree, h::UInt) =
    hash(CosmoReaderBase.get_dir(t.simulation), hash(t.format.type, hash(:IllustrisMergerTree, h)))

Base.:(==)(n1::IllustrisMergerTreeNode, n2::IllustrisMergerTreeNode) =
    n1.row == n2.row && n1.file == n2.file && n1.group == n2.group && n1.tree == n2.tree
Base.hash(n::IllustrisMergerTreeNode, h::UInt) =
    hash(n.row, hash(n.file, hash(n.group, hash(:IllustrisMergerTreeNode, h))))

# The compact forms, e.g., in collections and error messages, leave out the config of the simulation.
Base.show(io::IO, t::IllustrisMergerTree) =
    print(io, t.format.name, " merger tree of ", CosmoReaderBase.get_name(t.simulation))
Base.show(io::IO, n::IllustrisMergerTreeNode) = print(
    io,
    "Node of subhalo ",
    _subhaloid(n),
    " of snapshot ",
    CosmoReaderBase.get_snapshotid(n),
    " in the ",
    n.tree,
)


function _tree_format(type)
    for format in _TREE_FORMATS
        format.type === type && return format
    end
    throw(
        ArgumentError(
            "the type of the merger tree has to be :sublink, :sublink_gal, or :lhalotree, but is $(repr(type))",
        ),
    )
end

_tree_dir(sim::IllustrisSimulation, format::TreeFormat) =
    joinpath(CosmoReaderBase.get_dir(sim), "postprocessing", "trees", format.name)

# The paths of the files of the merger tree by their numbers.
function _tree_files(sim::IllustrisSimulation, format::TreeFormat)
    dir = _tree_dir(sim, format)
    files = Dict{Int,String}()
    isdir(dir) || return files
    for name in readdir(dir; sort=false)
        m = match(format.files, name)
        isnothing(m) && continue
        number = parse(Int, something(m[1]))
        haskey(files, number) && throw(
            ArgumentError(
                "$dir has several files of the $(format.name) merger tree with the number $number: " *
                "$(basename(files[number])) and $name",
            ),
        )
        files[number] = joinpath(dir, name)
    end
    return files
end

"""
    CosmoReaderBase.has_tree(sim::IllustrisSimulation; type=:sublink) -> Bool

Returns whether the simulation has the files of the merger tree of the given type, `:sublink`,
`:sublink_gal`, or `:lhalotree`.

# Examples
```jldoctest
julia> has_tree(sim), has_tree(sim; type=:lhalotree)
(true, true)
```
"""
CosmoReaderBase.has_tree(sim::IllustrisSimulation; type::Symbol=:sublink) =
    !isempty(_tree_files(sim, _tree_format(type)))

"""
    CosmoReaderBase.get_tree(sim::IllustrisSimulation; type=:sublink) -> IllustrisReader.IllustrisMergerTree

Returns the merger tree of the simulation of the given type: `:sublink`, which follows the dark matter of the subhalos,
`:sublink_gal`, the version of SubLink that follows their stars and star-forming gas, or `:lhalotree`. The functions that
use the merger tree of a halo, such as `first_progenitor`, also have the keyword argument `type`.

The files of `:sublink_gal` are not part of the public data release. Its tree has only subhalos with stars or
star-forming gas, and the following descriptions of SubLink also apply to it.

The nodes have the properties of the subhalos and halos in the group catalogs that the files of the tree include. A name
that both have, e.g., `:pos`, is the property of the subhalo, and the one of the halo is given by the name of its field,
e.g., `:GroupPos`. In SubLink, `:tree_mass` is the mass `Mass` of the particles that it follows, and `:MassHistory` the
sum of these masses along the main branch.

`nodes_in_tree` and `read_tree` return the last descendant of a node and all its progenitors. The other subhalos in the
same halo are found with `halos_in_fof`, but cannot be columns of `read_tree`. In SubLink, `halos_in_fof` returns them by
decreasing `:MassHistory`, which can differ from the order in the group catalog, and without the ones that are not in the
tree.

For many nodes, e.g., all mergers along the main branch of a massive halo, `read_tree` is faster than using the nodes one
by one, since it reads all progenitors at once.

# Examples
```jldoctest
julia> tree = get_tree(sim)
SubLink merger tree of Box

julia> node = get_tree_node(tree, Subhalo(get_snapshot(sim, 99), 0))
Node of subhalo 0 of snapshot 99 in the SubLink merger tree of Box

julia> first_progenitor(node)
Node of subhalo 0 of snapshot 98 in the SubLink merger tree of Box
```
"""
function CosmoReaderBase.get_tree(sim::IllustrisSimulation; type::Symbol=:sublink)
    format = _tree_format(type)
    return _cached!(() -> _open_tree(sim, format), _cache(sim).trees, type)::IllustrisMergerTree
end

function _open_tree(sim::IllustrisSimulation, format::TreeFormat; nrows=_BLOCK_ROWS, maxblocks=_MAX_BLOCKS)
    files = _tree_files(sim, format)
    isempty(files) && throw(
        ArgumentError(
            "$(CosmoReaderBase.get_name(sim)) has no files of the $(format.name) merger tree in " *
            _tree_dir(sim, format),
        ),
    )
    fields = h5open(files[minimum(keys(files))], "r") do f
        Set{String}(keys(format.issublink ? f : f["Tree0"]::HDF5.Group))
    end
    return IllustrisMergerTree(
        sim,
        format,
        files,
        fields,
        _default_tree_config(),
        TreeBlocks(nrows, maxblocks),
        Once{Vector{Int}}(),
        Once{Union{Nothing,Vector{CosmoReaderBase.SnapParams{Float64,Float64}}}}(),
    )
end

function _tree_file(tree::IllustrisMergerTree, number)
    haskey(tree.files, number) || throw(
        ArgumentError(
            "the $tree has no file with the number $number in $(_tree_dir(tree.simulation, tree.format))",
        ),
    )
    return tree.files[number]
end

# Calls `f` with the file or the group in the file that holds the fields of the tree with the number `group`.
_open_group(f, tree::IllustrisMergerTree, file, group) = h5open(_tree_file(tree, file), "r") do io
    f(tree.format.issublink ? io : io["Tree$group"]::HDF5.Group)
end

_tree_dataset(g, field) = g[field]::HDF5.Dataset

# The type of the values of a dataset is only known when they are read, so it is asserted for the code that uses them.
_read_ints(dset, range) = Vector{Int}(_read_range(dset, range))::Vector{Int}


# The block with the row and the index of the row in it.
function _block(n::IllustrisMergerTreeNode)
    b = n.tree.blocks
    k, i = divrem(n.row - 1, b.nrows)
    key = (n.file, n.group, k)
    block = @lock b.lock begin
        b.time += 1
        entry = get(b.blocks, key, nothing)
        if isnothing(entry)
            newblock = _read_block(n.tree, n.file, n.group, k * b.nrows)
            length(b.blocks) >= b.maxblocks &&
                delete!(b.blocks, argmin(key -> b.blocks[key][2][], keys(b.blocks)))
            b.blocks[key] = (newblock, Ref(b.time))
            newblock
        else
            entry[2][] = b.time
            entry[1]
        end
    end
    i < length(block.snapshotid) || throw(
        ArgumentError(
            "the row $(n.row) is after the last row of the $(n.tree) in $(_tree_file(n.tree, n.file))",
        ),
    )
    return block, i + 1
end

# Reads the block of rows after the first `offset` rows.
function _read_block(tree::IllustrisMergerTree, file, group, offset)
    format = tree.format
    return _open_group(tree, file, group) do g
        total = length(_tree_dataset(g, format.subhaloid))
        offset < total || throw(
            ArgumentError(
                "the row $(offset + 1) is after the last row of the $tree in $(_tree_file(tree, file))",
            ),
        )
        range = (offset + 1):min(offset + tree.blocks.nrows, total)
        links = _link_rows(g, format, range, total)
        TreeBlock(
            links(format.first_progenitor),
            links(format.next_progenitor),
            links(format.descendant),
            links(format.first_in_fof),
            links(format.next_in_fof),
            _tree_dataset(g, "SnapNum")[range],
            _tree_dataset(g, format.subhaloid)[range],
        )
    end
end

# A function that returns the 1-based rows of the nodes that a field links to from the rows `range`, or 0 for none.
function _link_rows(g, format::TreeFormat, range, total)
    # the number that is added to a link for its row
    shifts =
        format.issublink ? range .- _read_ints(_tree_dataset(g, "SubhaloID"), range) : fill(1, length(range))
    return function (field)
        links = _read_ints(_tree_dataset(g, field), range)
        rows = map((link, shift) -> link < 0 ? 0 : link + shift, links, shifts)
        all(((link, row),) -> link < 0 || 1 <= row <= total, zip(links, rows)) || throw(
            ArgumentError(
                "the field $field of the $(format.name) merger tree links to nodes outside of $(HDF5.filename(g))",
            ),
        )
        return Vector{Int32}(rows)
    end
end

_linked(n::IllustrisMergerTreeNode, row) =
    iszero(row) ? nothing : IllustrisMergerTreeNode(n.tree, n.file, n.group, Int(row))

for (f, link) in (
    (:first_progenitor, :first_progenitor),
    (:descendant, :descendant),
    (:next_progenitor_sibling, :next_progenitor),
    (:next_halo_in_fof, :next_in_fof),
)
    @eval function CosmoReaderBase.$f(n::IllustrisMergerTreeNode)
        block, i = _block(n)
        return _linked(n, block.$link[i])
    end
end

function CosmoReaderBase.first_halo_in_fof(n::IllustrisMergerTreeNode)
    block, i = _block(n)
    row = Int(block.first_in_fof[i])
    iszero(row) && throw(ArgumentError("the $n has no first subhalo in its halo"))
    return IllustrisMergerTreeNode(n.tree, n.file, n.group, row)
end

function CosmoReaderBase.get_snapshotid(n::IllustrisMergerTreeNode)
    block, i = _block(n)
    return Int(block.snapshotid[i])
end

function _subhaloid(n::IllustrisMergerTreeNode)
    block, i = _block(n)
    return Int(block.subhaloid[i])
end

CosmoReaderBase.get_tree_subhalo_identifiers(n::IllustrisMergerTreeNode) = (; subhaloid=_subhaloid(n))


function CosmoReaderBase.get_tree_node(tree::IllustrisMergerTree, subhalo::Subhalo{<:IllustrisSnapshot})
    s = get_snapshot(subhalo)
    get_simulation(s) == tree.simulation ||
        throw(ArgumentError("$s is not a snapshot of the simulation of the $tree"))
    _check_id(subhalo.id, last(_starts(s, Subhalo)), Subhalo, s)
    location = _node_location(tree, s, subhalo.id)
    isnothing(location) && throw(ArgumentError("the subhalo $(subhalo.id) of $s is not in the $tree"))
    node = IllustrisMergerTreeNode(tree, location...)
    # the offsets have to be the ones of the files of the tree
    CosmoReaderBase.get_snapshotid(node) == s.id && _subhaloid(node) == subhalo.id ||
        throw(ArgumentError("the offsets of the subhalo $(subhalo.id) of $s are those of the $node"))
    return node
end

# The number of the file, the number of the tree in it, and the row of the node of the subhalo, or `nothing`.
function _node_location(tree::IllustrisMergerTree, s::IllustrisSnapshot, id)
    file = _offsets_file(s)
    isfile(file) ||
        throw(ArgumentError("finding the subhalos of $s in the $tree requires the offsets file $file"))
    return h5open(file, "r") do f
        path = "Subhalo/$(tree.format.name)"
        haskey(f, path) || throw(ArgumentError("the offsets file $file has no offsets of the $tree"))
        value(field) = Int((f["$path/$field"]::HDF5.Dataset)[id + 1])
        if tree.format.issublink
            row = value("RowNum")
            row < 0 && return nothing
            starts = _get!(() -> _read_tree_starts(tree, f), tree.starts)
            i = searchsortedlast(starts, row)
            return i - 1, 0, row - starts[i] + 1
        else
            location = (value("File"), value("Num"), value("Index") + 1)
            return location[2] < 0 ? nothing : location
        end
    end
end

# All offsets files have the same first rows of the files of the tree.
function _read_tree_starts(tree::IllustrisMergerTree, offsets)
    starts = Vector{Int}(read(offsets["FileOffsets/$(tree.format.name)"]::HDF5.Dataset))
    issetequal(keys(tree.files), 0:(length(starts) - 1)) || throw(
        ArgumentError(
            "the offsets of the $tree are for $(length(starts)) files, but it has the files with the numbers " *
            "$(sort!(collect(keys(tree.files))))",
        ),
    )
    iszero(first(starts)) && issorted(starts) ||
        throw(ArgumentError("the offsets of the files of the $tree are not sorted from 0"))
    return starts
end


# The field of the tree with the property, or `nothing` if it has none, and the config of the property. The identifiers of
# the subhalos come first, also if the tree does not have their field, so that they never give a property of the halo.
function _tree_field(tree::IllustrisMergerTree, prop::Symbol)
    config = CosmoReaderBase.get_config(tree.simulation)
    for c in (config.subhalo_config, config.halo_config, tree.config)
        haskey(c, prop) || continue
        field = get(tree.format.renamed, c[prop], c[prop])
        return field in tree.fields ? field : nothing, c
    end
    return nothing, tree.config
end

function _checked_tree_field(tree::IllustrisMergerTree, prop::Symbol)
    field, c = _tree_field(tree, prop)
    isnothing(field) && throw(ArgumentError("the nodes of the $tree have no property :$prop"))
    return field, c
end

CosmoReaderBase.has_prop(n::IllustrisMergerTreeNode, prop::Symbol) =
    !isnothing(first(_tree_field(n.tree, prop)))

function CosmoReaderBase.read_prop_simunits(n::IllustrisMergerTreeNode, prop::Symbol)
    field, c = _checked_tree_field(n.tree, prop)
    val = _open_group(n.tree, n.file, n.group) do g
        dset = _tree_dataset(g, field)
        ndims(dset) == 1 ? dset[n.row] : dset[:, n.row]
    end
    return _with_rownames(val, c, prop)
end

# Rows with at most this many other rows between them are read together, up to the number of rows that are held in memory
# at the same time in addition to the values of the nodes.
const _MAX_ROW_GAP = 1000
const _MAX_ROW_SPAN = 2^20

# The index of the last of the sorted `rows` that is read together with the one at the index `i`.
function _last_in_span(rows, i; maxgap=_MAX_ROW_GAP, maxspan=_MAX_ROW_SPAN)
    j = i
    while j < lastindex(rows) && rows[j + 1] - rows[j] <= maxgap + 1 && rows[j + 1] - rows[i] < maxspan
        j += 1
    end
    return j
end

function CosmoReaderBase.read_prop_simunits(nodes::AbstractVector{IllustrisMergerTreeNode}, prop::Symbol)
    isempty(nodes) &&
        throw(ArgumentError("the values of no nodes cannot be read, since their type depends on the nodes"))
    tree = first(nodes).tree
    all(n -> n.tree === tree, nodes) ||
        throw(ArgumentError("the nodes have to be nodes of the same merger tree"))
    field, c = _checked_tree_field(tree, prop)
    nodelist = collect(nodes)
    location(n) = (n.file, n.group, n.row)
    order = sortperm(nodelist; by=location)
    vals = Ref{Any}()
    k = 1
    while k <= length(order)
        n = nodelist[order[k]]
        l = k
        while l < length(order) && location(nodelist[order[l + 1]])[1:2] == (n.file, n.group)
            l += 1
        end
        _open_group(tree, n.file, n.group) do g
            dset = _tree_dataset(g, field)
            rows = [nodelist[order[m]].row for m in k:l]
            i = 1
            while i <= length(rows)
                j = _last_in_span(rows, i)
                span = rows[i]:rows[j]
                filevals = _read_range(dset, span)
                isassigned(vals) || (vals[] = _similar(filevals, length(order)))
                inds = order[(k + i - 1):(k + j - 1)]
                _copy_values!(vals[], inds, filevals, rows[i:j] .- (first(span) - 1))
                i = j + 1
            end
        end
        k = l + 1
    end
    return _with_rownames(vals[], c, prop)
end

# The parameters of the unit conversions of a snapshot.
function _snapparams(tree::IllustrisMergerTree, snapshotid)
    params = _get!(() -> _read_tree_snapparams(tree.simulation), tree.snapparams)
    return isnothing(params) ? _snapparams(get_snapshot(tree.simulation, snapshotid)) : params[snapshotid + 1]
end

# The parameters of the snapshots by their IDs, which start at 0, with the redshifts in the header of LHaloTree, or
# `nothing` without its files. A main branch has nodes in up to 100 snapshots, whose headers are in as many files.
function _read_tree_snapparams(sim::IllustrisSimulation)
    files = _tree_files(sim, _LHALOTREE)
    isempty(files) && return nothing
    file = files[minimum(keys(files))]
    redshifts = h5open(f -> Vector{Float64}(read(f["Header/Redshifts"]::HDF5.Dataset)), file, "r")
    s = get_last_snapshot(sim)
    p = _snapparams(s)
    # the redshifts in the two headers are rounded differently
    s.id < length(redshifts) && isapprox(1 + redshifts[s.id + 1], 1 + p.z; rtol=1e-6) || throw(
        ArgumentError(
            "the redshifts in $file do not have the redshift $(p.z) of the $s at the index $(s.id + 1)",
        ),
    )
    return [CosmoReaderBase.SnapParams(p.h0, z) for z in redshifts]
end

function CosmoReaderBase.convert_halonode_prop(
    val,
    prop::Symbol,
    tree::IllustrisMergerTree,
    snapshotid;
    units::Symbol,
    unitful::Bool,
)
    units === :sim && return val
    _, c = _checked_tree_field(tree, prop)
    params = _snapparams(tree, snapshotid)
    return CosmoReaderBase.convert_sim_to(
        val,
        prop,
        c.units,
        params;
        propexp=c.dist_exponents,
        units,
        unitful,
    )
end


# Consecutive rows of nodes.
struct NodeRange <: AbstractVector{IllustrisMergerTreeNode}
    first::IllustrisMergerTreeNode
    length::Int
end

Base.size(r::NodeRange) = (r.length,)
function Base.getindex(r::NodeRange, i::Int)
    @boundscheck checkbounds(r, i)
    n = r.first
    return IllustrisMergerTreeNode(n.tree, n.file, n.group, n.row + i - 1)
end

function _last_descendant(node::IllustrisMergerTreeNode)
    for desc in descendants(node)
        node = desc
    end
    return node
end

# In SubLink, the last descendant and all its progenitors are consecutive rows in the order of the default method.
function CosmoReaderBase.nodes_in_tree(node::IllustrisMergerTreeNode)
    node.tree.format.issublink ||
        return invoke(nodes_in_tree, Tuple{CosmoReaderBase.AbstractSimulationMergerTreeNode}, node)
    root = _last_descendant(node)
    n = _open_group(root.tree, root.file, root.group) do g
        _tree_dataset(g, "LastProgenitorID")[root.row] - _tree_dataset(g, "SubhaloID")[root.row] + 1
    end
    return NodeRange(root, Int(n))
end

const _TREE_RELATIONS = (:first_progenitor, :descendant, :next_progenitor_sibling)

function CosmoReaderBase.read_tree(
    tree::IllustrisMergerTree,
    halo::Union{Halo,Subhalo},
    relations::Tuple,
    propnames::Tuple,
    idnames::Tuple;
    units::Symbol,
    unitful::Bool,
)
    issubset(relations, _TREE_RELATIONS) || throw(
        ArgumentError(
            "the relations $(join(setdiff(relations, _TREE_RELATIONS), ", ")) cannot be read as columns, since the " *
            "other subhalos of a halo can be in other trees; use the functions of these names with the nodes",
        ),
    )
    # the general method, which follows the links from node to node
    tree.format.issublink || return invoke(
        read_tree,
        Tuple{CosmoReaderBase.AbstractMergerTree,CosmoReaderBase.AbstractHalo,Tuple,Tuple,Tuple},
        tree,
        halo,
        relations,
        propnames,
        idnames;
        units,
        unitful,
    )
    CosmoReaderBase.assert_unit_type(units)
    node = get_tree_node(tree, halo)
    nodes = nodes_in_tree(node)
    root = first(nodes)
    range = root.row:(root.row + length(nodes) - 1)
    fields = [_checked_tree_field(tree, prop)[1] for prop in propnames]
    links, vals, snapshotids, subhaloids = _open_group(tree, root.file, root.group) do g
        _read_relations(g, tree.format, relations, range),
        map(field -> _read_range(_tree_dataset(g, field), range), fields),
        _read_ints(_tree_dataset(g, "SnapNum"), range),
        :subhaloid in idnames ? _read_ints(_tree_dataset(g, tree.format.subhaloid), range) : Int[]
    end
    propcolumns = map(propnames, Tuple(vals)) do prop, val
        units === :sim && return val
        CosmoReaderBase.convert_halonode_props(val, prop, tree, snapshotids; units, unitful)
    end
    idcolumns = map(name -> name === :snapshotid ? snapshotids : subhaloids, idnames)
    columns = merge(
        NamedTuple{relations}(links),
        NamedTuple{propnames}(propcolumns),
        NamedTuple{idnames}(idcolumns),
    )
    return CosmoReaderBase.SimulationColumnTree(
        tree,
        columns;
        units,
        unitful,
        halo,
        halorow=node.row - root.row + 1,
    )
end

# The relations of a node of SubLink and all its progenitors, which are the rows `range`, as indices in `range`, or 0 for
# none. In depth-first order, the progenitors of a node come after it in the order in which they are linked, so all
# relations follow from the descendants.
function _read_relations(g, format::TreeFormat, relations, range)
    isempty(relations) && return ()
    # the IDs of the nodes in a tree increase by 1 from row to row
    rootid = Int(_tree_dataset(g, "SubhaloID")[first(range)])
    descendants = _descendant_indices(_read_ints(_tree_dataset(g, format.descendant), range), rootid, format)
    relations == (:descendant,) && return (descendants,)
    first_progenitors, next_progenitors = _progenitor_indices(descendants)
    return map(relations) do relation
        relation === :first_progenitor ? first_progenitors :
        relation === :descendant ? descendants : next_progenitors
    end
end

function _descendant_indices(ids, rootid, format)
    inds = zeros(Int32, length(ids))
    # the first node is the last descendant
    for i in 2:length(ids)
        ind = ids[i] - rootid + 1
        1 <= ind < i || throw(
            ArgumentError(
                "the descendant of the node $(rootid + i - 1) in $(format.name) is not a node before it in its " *
                "tree",
            ),
        )
        inds[i] = ind
    end
    return inds
end

function _progenitor_indices(descendants)
    first_progenitors, next_progenitors = zero(descendants), zero(descendants)
    # the progenitor of each node that was found last
    last_progenitors = zero(descendants)
    for i in 2:length(descendants)
        desc = descendants[i]
        previous = last_progenitors[desc]
        if iszero(previous)
            first_progenitors[desc] = i
        else
            next_progenitors[previous] = i
        end
        last_progenitors[desc] = i
    end
    return first_progenitors, next_progenitors
end
