# Mock output of an IllustrisTNG simulation, with the file layout, attributes, and number types of TNG50-1.

using HDF5: attributes, create_group, delete_object, h5open

const MOCK_H0 = 0.5
const MOCK_BOXSIZE = 500.0 # ckpc/h
# the redshifts of the snapshots by their IDs
const MOCK_REDSHIFTS = Dict(97 => 3.0, 98 => 1.0, 99 => 0.0)

function _write_header(f, z)
    h = attributes(create_group(f, "Header"))
    h["BoxSize"] = MOCK_BOXSIZE
    h["HubbleParam"] = MOCK_H0
    h["Omega0"] = 0.3
    h["OmegaLambda"] = 0.7
    h["Redshift"] = z
    h["Time"] = 1 / (1 + z)
    return h
end

function _write_mockfile(write_content, file, z)
    mkpath(dirname(file))
    h5open(f -> (write_content(f, _write_header(f, z)); nothing), file, "w")
    return file
end
_write_mockfile(file, z) = _write_mockfile(Returns(nothing), file, z)

# The fields of the halos and subhalos of the snapshots 98 and 99 in simulation units. The first two halos have the
# subhalos 0 to 2 and 3 to 4, and the last one has none.
const MOCK_HALOS = Dict(
    "GroupFirstSub" => Int32[0, 3, -1],
    "GroupNsubs" => Int32[3, 2, 0],
    "GroupLen" => Int32[60, 30, 10],
    "GroupLenType" => Int32[20 10 0; 30 15 10; 0 0 0; 0 0 0; 9 5 0; 1 0 0],
    "GroupMass" => Float32[6, 3, 1],
    "GroupPos" => Float32[100 300 499; 110 310 1; 120 320 250],
    "GroupVel" => Float32[10 20 30; -10 -20 -30; 0 0 0],
    "Group_M_Crit200" => Float32[5, 2, 0],
    "Group_R_Crit200" => Float32[50, 40, 0],
)
const MOCK_SUBHALOS = Dict(
    "SubhaloGrNr" => Int32[0, 0, 0, 1, 1],
    # the index of the parent within the halo; the main subhalo of the second halo has a parent, as in some TNG halos
    "SubhaloParent" => Int32[0, 0, 1, 1, 0],
    "SubhaloLen" => Int32[37, 10, 4, 20, 5],
    "SubhaloLenType" => Int32[10 4 2 6 2; 20 5 2 10 3; 0 0 0 0 0; 0 0 0 0 0; 6 1 0 4 0; 1 0 0 0 0],
    "SubhaloMass" => Float32[4, 1, 0.5, 2, 0.5],
    "SubhaloMassType" => Float32[1 0 0 1 0; 2 1 0.5 1 0.5; 0 0 0 0 0; 0 0 0 0 0; 1 0 0 0 0; 0 0 0 0 0],
    "SubhaloPos" => Float32[100 105 106 300 305; 110 115 116 310 315; 120 125 126 320 325],
    "SubhaloVmax" => Float32[200, 80, 40, 150, 50],
)
# The particles outside of the halos by type, which follow the ones of the halos. The tracers do not belong to halos.
const MOCK_OUTSIDE = [5, 5, 0, 7, 1, 1]
# the numbers of particles by type (rows) in the files (columns)
const MOCK_PARTICLE_NUMBERS = [15 0 20; 12 33 15; 0 0 0; 0 7 0; 15 0 0; 0 0 2]
const MOCK_MASSTABLE = [0.0, 0.5, 0.0, 0.25, 0.0, 0.0]

# The 0-based indices of the first particles of each type of the halos, and of the subhalos, by type (rows).
function _mock_halo_starts()
    halolens, sublens = MOCK_HALOS["GroupLenType"], MOCK_SUBHALOS["SubhaloLenType"]
    halostarts = cumsum(hcat(zeros(Int, 6), halolens[:, 1:(end - 1)]); dims=2)
    substarts = zeros(Int, size(sublens))
    for (k, halo) in pairs(MOCK_SUBHALOS["SubhaloGrNr"])
        previous = findall(==(halo), MOCK_SUBHALOS["SubhaloGrNr"][1:(k - 1)])
        substarts[:, k] = halostarts[:, halo + 1] .+ vec(sum(sublens[:, previous]; dims=2))
    end
    return halostarts, substarts
end

# The fields of the particles of the type `t` (0 to 5) in simulation units. The particles of the halos are around the
# halo centers, wrapped around the borders of the box, and the other ones are around the point (400, 60, 400).
function mock_particles(t)
    halolens = MOCK_HALOS["GroupLenType"][t + 1, :]
    n = sum(halolens) + MOCK_OUTSIDE[t + 1]
    centers = [MOCK_HALOS["GroupPos"] [400, 60, 400]]
    halo = reduce(vcat, [fill(k, len) for (k, len) in pairs([halolens; MOCK_OUTSIDE[t + 1]])])
    if t == 3
        return Dict("TracerID" => collect(UInt64, 3001:(3000 + n)), "ParentID" => collect(UInt64, 1:n))
    end
    offsets(k) = 20 .* sin.(k .* [1.0, 2.0, 3.0] .+ t)
    pos = reduce(hcat, [mod.(centers[:, halo[k]] .+ offsets(k), MOCK_BOXSIZE) for k in 1:n])
    fields = Dict{String,Any}(
        "Coordinates" => pos,
        # the IDs are not sorted
        "ParticleIDs" => UInt64[1000t + mod(7k, 101) for k in 1:n],
        "Velocities" => Float32[100d + k for d in 1:3, k in 1:n],
    )
    t == 1 || (fields["Masses"] = Float32.(1 .+ (1:n) ./ 100))
    t in (0, 4) && (fields["GFM_Metals"] = Float32[e / 10 + k / 1000 for e in 1:10, k in 1:n])
    # the wind particles have formation times of at most 0
    t == 4 && (
        fields["GFM_StellarFormationTime"] =
            Float32[k in (2, 9) ? -0.5 : k in (12, 15) ? 0 : 0.4 for k in 1:n]
    )
    t == 0 && (fields["Density"] = Float32.(1:n))
    # a field that is not in the config
    t == 0 && (fields["UnknownField"] = Float32.(1:n))
    return fields
end

# the numbers of halos and subhalos in the files of the group catalogs
const MOCK_HALO_NUMBERS = [1, 0, 2]
const MOCK_SUBHALO_NUMBERS = [2, 3, 0]

_file_starts(numbers) = cumsum([0; numbers[begin:(end - 1)]])

function _write_group(f, name, fields, range)
    g = create_group(f, name)
    # files without halos have no datasets
    isempty(range) && return nothing
    for (field, vals) in fields
        g[field] = ndims(vals) == 1 ? vals[range] : vals[:, range]
    end
    return nothing
end

# Writes the group catalog of the snapshot `id`, which has no halos for `empty=true`, and its offsets file.
function _write_catalog(dir, id, z; empty::Bool)
    padded = lpad(id, 3, '0')
    nhalos, nsubhalos = (empty ? zero(n) : n for n in (MOCK_HALO_NUMBERS, MOCK_SUBHALO_NUMBERS))
    halostarts, substarts = _file_starts(nhalos), _file_starts(nsubhalos)
    for i in eachindex(nhalos, nsubhalos)
        file = joinpath(dir, "output", "groups_$padded", "fof_subhalo_tab_$padded.$(i - 1).hdf5")
        _write_mockfile(file, z) do f, h
            h["NumFiles"] = Int32(length(nhalos))
            h["Ngroups_ThisFile"], h["Ngroups_Total"] = Int32(nhalos[i]), Int32(sum(nhalos))
            h["Nsubgroups_ThisFile"], h["Nsubgroups_Total"] = Int32(nsubhalos[i]), Int32(sum(nsubhalos))
            _write_group(f, "Group", MOCK_HALOS, halostarts[i] .+ (1:nhalos[i]))
            _write_group(f, "Subhalo", MOCK_SUBHALOS, substarts[i] .+ (1:nsubhalos[i]))
        end
    end
    offsets = joinpath(dir, "postprocessing", "offsets", "offsets_$padded.hdf5")
    mkpath(dirname(offsets))
    h5open(offsets, "w") do f
        g = create_group(f, "FileOffsets")
        g["Group"] = halostarts
        g["Subhalo"] = substarts
        empty && return nothing
        g["SnapByType"] = reduce(hcat, [vec(sum(MOCK_PARTICLE_NUMBERS[:, 1:(i - 1)]; dims=2)) for i in 1:3])
        create_group(f, "Group")["SnapByType"], create_group(f, "Subhalo")["SnapByType"] = _mock_halo_starts()
    end
    return nothing
end

# Writes the particle files of the snapshot `id`.
function _write_snapshot(dir, id, z)
    padded = lpad(id, 3, '0')
    totals = vec(sum(MOCK_PARTICLE_NUMBERS; dims=2))
    for i in axes(MOCK_PARTICLE_NUMBERS, 2)
        file = joinpath(dir, "output", "snapdir_$padded", "snap_$padded.$(i - 1).hdf5")
        _write_mockfile(file, z) do f, h
            h["NumFilesPerSnapshot"] = Int32(size(MOCK_PARTICLE_NUMBERS, 2))
            h["NumPart_ThisFile"] = Int32.(MOCK_PARTICLE_NUMBERS[:, i])
            h["NumPart_Total"] = UInt32.(totals)
            h["NumPart_Total_HighWord"] = zeros(UInt32, 6)
            h["MassTable"] = MOCK_MASSTABLE
            for t in 0:5
                n = MOCK_PARTICLE_NUMBERS[t + 1, i]
                iszero(n) && continue
                start = sum(MOCK_PARTICLE_NUMBERS[t + 1, 1:(i - 1)])
                _write_group(f, "PartType$t", mock_particles(t), start .+ (1:n))
            end
        end
    end
    return nothing
end

# The merger trees by file: the nodes of each tree with their snapshot, subhalo, index of the descendant among the nodes of
# the tree or 0, and halo. The progenitors of a node are in their order. The subhalo 4 of the snapshot 98 has no node.
const MOCK_TREES = [
    [[
        (; snap=99, id=0, desc=0, halo=0),
        (; snap=99, id=1, desc=0, halo=0),
        (; snap=99, id=2, desc=0, halo=0),
        (; snap=98, id=0, desc=1, halo=0),
        (; snap=98, id=1, desc=2, halo=0),
        (; snap=98, id=2, desc=1, halo=0),
    ],],
    [
        [
            (; snap=99, id=4, desc=0, halo=1),
            (; snap=99, id=3, desc=0, halo=1),
            (; snap=98, id=3, desc=2, halo=1),
        ],
        [(; snap=98, id=4, desc=0, halo=1)][1:0],
    ],
]

# The links of the nodes of a tree as indices of the nodes, or 0 for none.
function mock_links(tree)
    n = length(tree)
    progs = [findall(node -> node.desc == k, tree) for k in 1:n]
    fofs = [findall(node -> (node.snap, node.halo) == (tree[k].snap, tree[k].halo), tree) for k in 1:n]
    next(inds, k) = get(inds, findfirst(==(k), inds) + 1, 0)
    return (;
        first_progenitor=[get(p, 1, 0) for p in progs],
        descendant=[node.desc for node in tree],
        next_progenitor_sibling=[tree[k].desc == 0 ? 0 : next(progs[tree[k].desc], k) for k in 1:n],
        first_halo_in_fof=first.(fofs),
        next_halo_in_fof=[next(fofs[k], k) for k in 1:n],
    )
end

# The indices of the nodes of a tree in the order of SubLink, and the last progenitor of each node in this order.
function _depth_first(tree, links)
    order = Int[]
    last_progenitor = zeros(Int, length(tree))
    function visit(k)
        push!(order, k)
        prog = links.first_progenitor[k]
        while prog != 0
            visit(prog)
            prog = links.next_progenitor_sibling[prog]
        end
        last_progenitor[k] = last(order)
    end
    foreach(visit, findall(node -> node.desc == 0, tree))
    return order, last_progenitor
end

# Fields of the nodes that the group catalogs also have.
function _mock_node_fields(nodes)
    subs, halos = [mod1(n.id + 1, 5) for n in nodes], [mod1(n.halo + 1, 3) for n in nodes]
    select(vals, inds) = ndims(vals) == 1 ? vals[inds] : vals[:, inds]
    fields = Dict{String,Any}(
        field => select(MOCK_SUBHALOS[field], subs) for
        field in ("SubhaloMassType", "SubhaloPos", "SubhaloVmax")
    )
    fields["GroupPos"] = select(MOCK_HALOS["GroupPos"], halos)
    fields["SnapNum"] = [n.snap for n in nodes]
    return fields
end

# Writes the trees in the formats of SubLink and LHaloTree, and their offsets into the offsets files.
function write_mocktrees(dir, files)
    offsets = Dict{Tuple{Int,Int},NTuple{4,Int}}() # row and ID in SubLink, and the location in LHaloTree
    treedir(name) = mkpath(joinpath(dir, "postprocessing", "trees", name))
    sublinkstarts = Int[]
    nrows = 0
    for (i, trees) in pairs(files)
        push!(sublinkstarts, nrows)
        nodes = eltype(first(first(files)))[]
        ids = Dict(
            field => Int[] for field in (
                "SubhaloID",
                "TreeID",
                "LastProgenitorID",
                "FirstProgenitorID",
                "NextProgenitorID",
                "DescendantID",
                "FirstSubhaloInFOFGroupID",
                "NextSubhaloInFOFGroupID",
            )
        )
        h5open(joinpath(treedir("LHaloTree"), "trees_sf1_099.$(i - 1).hdf5"), "w") do f
            attributes(create_group(f, "Header"))["NtreesPerFile"] = length(trees)
            # the redshifts of all snapshots from 0 to 99
            f["Header/Redshifts"] = [get(MOCK_REDSHIFTS, id, 100.0 - id) for id in 0:99]
            for (t, tree) in pairs(trees)
                isempty(tree) && continue
                links = mock_links(tree)
                g = create_group(f, "Tree$(t - 1)")
                for (field, link) in (
                    "FirstProgenitor" => :first_progenitor,
                    "Descendant" => :descendant,
                    "NextProgenitor" => :next_progenitor_sibling,
                    "FirstHaloInFOFGroup" => :first_halo_in_fof,
                    "NextHaloInFOFGroup" => :next_halo_in_fof,
                )
                    g[field] = Int32.(links[link] .- 1)
                end
                for (field, vals) in _mock_node_fields(tree)
                    g[field == "SubhaloVmax" ? "SubhaloVMax" : field] =
                        field == "SnapNum" ? Int32.(vals) : vals
                end
                g["SubhaloNumber"] = Int32[n.id for n in tree]

                treeid = 10^10 * i + 10^6 * t
                order, last_progenitor = _depth_first(tree, links)
                nodeids = zeros(Int, length(tree))
                nodeids[order] = treeid .+ (0:(length(tree) - 1))
                id(k) = k == 0 ? -1 : nodeids[k]
                append!(ids["SubhaloID"], nodeids[order])
                append!(ids["TreeID"], fill(treeid, length(tree)))
                append!(ids["LastProgenitorID"], id.(last_progenitor[order]))
                append!(ids["FirstProgenitorID"], id.(links.first_progenitor[order]))
                append!(ids["NextProgenitorID"], id.(links.next_progenitor_sibling[order]))
                append!(ids["DescendantID"], id.(links.descendant[order]))
                append!(ids["FirstSubhaloInFOFGroupID"], id.(links.first_halo_in_fof[order]))
                append!(ids["NextSubhaloInFOFGroupID"], id.(links.next_halo_in_fof[order]))
                for (j, k) in pairs(order)
                    offsets[(tree[k].snap, tree[k].id)] = (nrows + length(nodes) + j - 1, i - 1, t - 1, k - 1)
                end
                append!(nodes, tree[order])
            end
        end
        h5open(joinpath(treedir("SubLink"), "tree_extended.$(i - 1).hdf5"), "w") do f
            foreach(field -> f[field] = ids[field], keys(ids))
            for (field, vals) in _mock_node_fields(nodes)
                f[field] = field == "SnapNum" ? Int16.(vals) : vals
            end
            f["SubfindID"] = Int32[n.id for n in nodes]
            f["Mass"] = Float32[n.id + n.snap / 100 for n in nodes]
        end
        nrows += length(nodes)
    end
    # the real directory also has a file with the links to all files
    touch(joinpath(treedir("SubLink"), "tree_extended.hdf5"))
    for snap in (98, 99)
        h5open(joinpath(dir, "postprocessing", "offsets", "offsets_0$snap.hdf5"), "r+") do f
            locations = [get(offsets, (snap, id), (-1, -1, -1, -1)) for id in 0:4]
            for name in ("SubLink", "LHaloTree")
                haskey(f["Subhalo"], name) && delete_object(f["Subhalo"], name)
            end
            haskey(f["FileOffsets"], "SubLink") && delete_object(f["FileOffsets"], "SubLink")
            f["FileOffsets/SubLink"] = sublinkstarts
            create_group(f["Subhalo"], "SubLink")["RowNum"] = Int32.(getindex.(locations, 1))
            g = create_group(f["Subhalo"], "LHaloTree")
            foreach((field, k) -> g[field] = Int32.(getindex.(locations, k)), ("File", "Num", "Index"), 2:4)
        end
    end
    return dir
end

# Writes a copy of the SubLink tree as SubLink_gal.
function _write_sublink_gal(dir)
    trees = joinpath(dir, "postprocessing", "trees")
    cp(joinpath(trees, "SubLink"), joinpath(trees, "SubLink_gal"))
    for snap in (98, 99)
        h5open(joinpath(dir, "postprocessing", "offsets", "offsets_0$snap.hdf5"), "r+") do f
            f["FileOffsets/SubLink_gal"] = read(f["FileOffsets/SubLink"])
            f["Subhalo/SubLink_gal/RowNum"] = read(f["Subhalo/SubLink/RowNum"])
        end
    end
    return dir
end

# Writes the simulation to `dir`, where snapshot 97 has no particle files and no halos, and returns `dir`.
function write_mockdata(dir)
    for (id, z) in MOCK_REDSHIFTS
        _write_catalog(dir, id, z; empty=(id == 97))
        id == 97 || _write_snapshot(dir, id, z)
    end
    write_mocktrees(dir, MOCK_TREES)
    return _write_sublink_gal(dir)
end
