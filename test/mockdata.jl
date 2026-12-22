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

function _write_mockfile(file, z)
    mkpath(dirname(file))
    h5open(f -> (_write_header(f, z); nothing), file, "w")
    return file
end

# Writes the simulation to `dir`, where snapshot 97 has no particle files, and returns `dir`.
function write_mockdata(dir)
    output = joinpath(dir, "output")
    for (id, z) in MOCK_REDSHIFTS
        padded = lpad(id, 3, '0')
        for i in 0:1
            _write_mockfile(joinpath(output, "groups_$padded", "fof_subhalo_tab_$padded.$i.hdf5"), z)
            id == 97 || _write_mockfile(joinpath(output, "snapdir_$padded", "snap_$padded.$i.hdf5"), z)
        end
    end
    return dir
end
