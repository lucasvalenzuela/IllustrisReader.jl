# Mock output of an IllustrisTNG simulation, with the file layout, attributes, and number types of TNG50-1.

using HDF5: attributes, create_group, h5open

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

# Writes the simulation to `dir`, where snapshot 97 has no particle files and no halos, and returns `dir`.
function write_mockdata(dir)
    for (id, z) in MOCK_REDSHIFTS
        _write_catalog(dir, id, z; empty=(id == 97))
        id == 97 || _write_snapshot(dir, id, z)
    end
    return dir
end
