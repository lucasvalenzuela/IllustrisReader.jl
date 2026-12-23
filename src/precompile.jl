# The workload compiles what most sessions run first: creating a simulation, with its large default configs, and reading
# halos and subhalos. It reads a group catalog with one halo and one subhalo in the number types of TNG, which it writes
# to a temporary directory.

function _pc_write_catalog(dir)
    catalog = joinpath(dir, "output", "groups_099", "fof_subhalo_tab_099.0.hdf5")
    offsets = joinpath(dir, "postprocessing", "offsets", "offsets_099.hdf5")
    foreach(file -> mkpath(dirname(file)), (catalog, offsets))
    h5open(catalog, "w") do f
        header = attributes(create_group(f, "Header"))
        for (name, val) in (
            "BoxSize" => 1000.0,
            "HubbleParam" => 0.7,
            "Omega0" => 0.3,
            "OmegaLambda" => 0.7,
            "Redshift" => 0.0,
            "Time" => 1.0,
            "NumFiles" => Int32(1),
            "Ngroups_ThisFile" => Int32(1),
            "Ngroups_Total" => Int32(1),
            "Nsubgroups_ThisFile" => Int32(1),
            "Nsubgroups_Total" => Int32(1),
        )
            header[name] = val
        end
        f["Group/GroupFirstSub"] = Int32[0]
        f["Group/GroupNsubs"] = Int32[1]
        f["Group/GroupPos"] = ones(Float32, 3, 1)
        f["Group/Group_M_Crit200"] = ones(Float32, 1)
        f["Subhalo/SubhaloGrNr"] = Int32[0]
        f["Subhalo/SubhaloPos"] = ones(Float32, 3, 1)
        f["Subhalo/SubhaloVmax"] = ones(Float32, 1)
    end
    h5open(offsets, "w") do f
        f["FileOffsets/Group"] = [0]
        f["FileOffsets/Subhalo"] = [0]
    end
    return dir
end

function _pc_read_halos(dir)
    sim = IllustrisSimulation(dir; name="Precompile")
    snap = get_snapshot(sim, 99)
    halo = first(read_halos(snap, [:mcri, :pos]))
    read_prop(halo, :pos)
    subhalo = get_main_subhalo(halo)::Subhalo
    read_prop(subhalo, :vmax)
    get_halo(subhalo)
    return nothing
end

@setup_workload begin
    dir = _pc_write_catalog(mktempdir())
    @compile_workload _pc_read_halos(dir)
    rm(dir; recursive=true)
end
