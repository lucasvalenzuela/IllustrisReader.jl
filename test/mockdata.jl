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
    "SubhaloLen" => Int32[40, 10, 5, 20, 5],
    "SubhaloMass" => Float32[4, 1, 0.5, 2, 0.5],
    "SubhaloMassType" => Float32[1 0 0 1 0; 2 1 0.5 1 0.5; 0 0 0 0 0; 0 0 0 0 0; 1 0 0 0 0; 0 0 0 0 0],
    "SubhaloPos" => Float32[100 105 106 300 305; 110 115 116 310 315; 120 125 126 320 325],
    "SubhaloVmax" => Float32[200, 80, 40, 150, 50],
)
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
    end
    return nothing
end

# Writes the simulation to `dir`, where snapshot 97 has no particle files and no halos, and returns `dir`.
function write_mockdata(dir)
    output = joinpath(dir, "output")
    for (id, z) in MOCK_REDSHIFTS
        padded = lpad(id, 3, '0')
        _write_catalog(dir, id, z; empty=(id == 97))
        for i in 0:1
            id == 97 || _write_mockfile(joinpath(output, "snapdir_$padded", "snap_$padded.$i.hdf5"), z)
        end
    end
    return dir
end
