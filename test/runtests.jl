using IllustrisReader
using Test
using HDF5: h5open
using Aqua
using ExplicitImports
using JET

include("mockdata.jl")

const IR = IllustrisReader
const CRB = IllustrisReader.CosmoReaderBase

# A new temporary directory as its real path, since simulations hold their directory with symbolic links resolved.
realtempdir() = realpath(mktempdir())

const MOCKDIR = write_mockdata(realtempdir())
mock_simulation() = IllustrisSimulation(MOCKDIR; name="Box")

# The names of the datasets in the files of TNG50-1 and TNG50-2.
const TNG_PARTICLE_FIELDS = split("""
    CenterOfMass Coordinates Density ElectronAbundance EnergyDissipation GFM_AGNRadiation GFM_CoolingRate
    GFM_Metallicity GFM_Metals GFM_MetalsTagged GFM_WindDMVelDisp GFM_WindHostHaloMass InternalEnergy
    InternalEnergyOld Machnumber MagneticField MagneticFieldDivergence Masses NeutralHydrogenAbundance ParticleIDs
    Potential StarFormationRate SubfindDMDensity SubfindDensity SubfindHsml SubfindVelDisp Velocities ParentID TracerID
    BirthPos BirthVel GFM_InitialMass GFM_StellarFormationTime GFM_StellarPhotometrics StellarHsml BH_BPressure
    BH_CumEgyInjection_QM BH_CumEgyInjection_RM BH_CumMassGrowth_QM BH_CumMassGrowth_RM BH_Density BH_HostHaloMass
    BH_Hsml BH_Mass BH_Mdot BH_MdotBondi BH_MdotEddington BH_Pressure BH_Progs BH_U Pressure TimeStep TimebinHydro""")
const TNG_HALO_FIELDS = split("""
    GroupBHMass GroupBHMdot GroupCM GroupFirstSub GroupGasMetalFractions GroupGasMetallicity GroupLen GroupLenType
    GroupMass GroupMassType GroupNsubs GroupPos GroupSFR GroupStarMetalFractions GroupStarMetallicity GroupVel
    GroupWindMass Group_M_Crit200 Group_M_Crit500 Group_M_Mean200 Group_M_TopHat200 Group_R_Crit200 Group_R_Crit500
    Group_R_Mean200 Group_R_TopHat200""")
const TNG_SUBHALO_FIELDS = split("""
    SubhaloBHMass SubhaloBHMdot SubhaloBfldDisk SubhaloBfldHalo SubhaloCM SubhaloFlag SubhaloGasMetalFractions
    SubhaloGasMetalFractionsHalfRad SubhaloGasMetalFractionsMaxRad SubhaloGasMetalFractionsSfr
    SubhaloGasMetalFractionsSfrWeighted SubhaloGasMetallicity SubhaloGasMetallicityHalfRad
    SubhaloGasMetallicityMaxRad SubhaloGasMetallicitySfr SubhaloGasMetallicitySfrWeighted SubhaloGrNr
    SubhaloHalfmassRad SubhaloHalfmassRadType SubhaloIDMostbound SubhaloLen SubhaloLenType SubhaloMass
    SubhaloMassInHalfRad SubhaloMassInHalfRadType SubhaloMassInMaxRad SubhaloMassInMaxRadType SubhaloMassInRad
    SubhaloMassInRadType SubhaloMassType SubhaloParent SubhaloPos SubhaloSFR SubhaloSFRinHalfRad SubhaloSFRinMaxRad
    SubhaloSFRinRad SubhaloSpin SubhaloStarMetalFractions SubhaloStarMetalFractionsHalfRad
    SubhaloStarMetalFractionsMaxRad SubhaloStarMetallicity SubhaloStarMetallicityHalfRad SubhaloStarMetallicityMaxRad
    SubhaloStellarPhotometrics SubhaloStellarPhotometricsMassInRad SubhaloStellarPhotometricsRad SubhaloVel
    SubhaloVelDisp SubhaloVmax SubhaloVmaxRad SubhaloWindMass""")

# The factor from simulation units to `units` and the unit of a property.
function conversion(c, prop; h0, z, units)
    f, unit = c.units[prop]
    factor = isnothing(f) ? 1.0 : f((; h0, z))
    units === :physical && (factor /= (1 + z)^get(c.dist_exponents, prop, 0))
    return factor * (isnothing(unit) ? 1 : unit)
end

@testset "IllustrisReader.jl" begin
    @testset "Code quality" begin
        Aqua.test_all(IllustrisReader)
        @test check_no_stale_explicit_imports(IllustrisReader) === nothing
        @test check_no_self_qualified_accesses(IllustrisReader) === nothing
        if JET.JET_AVAILABLE
            JET.test_package(IllustrisReader; target_modules=(IllustrisReader,))
        end
    end

    @testset "Default configs" begin
        particles, halos, subhalos =
            IR.default_particle_config(), IR.default_halo_config(), IR.default_subhalo_config()
        for (c, fields) in
            ((particles, TNG_PARTICLE_FIELDS), (halos, TNG_HALO_FIELDS), (subhalos, TNG_SUBHALO_FIELDS))
            @test filter(field -> !ConfigManager.hasname(c, field), fields) == []
            # each property can be read with its name in the files
            @test all(name -> c[Symbol(name)] == name, keys(c.props))
        end

        # the masses and radii of the halos have the identifiers of GadgetReader
        for (q, name) in ((:m, "M"), (:r, "R"))
            @test halos[Symbol(q, "200_crit")] == halos[Symbol(q, "cri")] == "Group_$(name)_Crit200"
            @test halos[Symbol(q, "500_crit")] == halos[Symbol(q, "5cc")] == "Group_$(name)_Crit500"
            @test halos[Symbol(q, "200_mean")] == halos[Symbol(q, "mea")] == "Group_$(name)_Mean200"
            @test halos[Symbol(q, "vir")] == halos[Symbol(q, "top")] == "Group_$(name)_TopHat200"
            @test !haskey(halos, Symbol(q, "200"))
        end

        # the units in the files, from the data specification of TNG
        h0, z = 0.5, 1.0
        a = 1 / (1 + z)
        physical(c, prop) = conversion(c, prop; h0, z, units=:physical)
        @test physical(particles, :Coordinates) ≈ a / h0 * u"kpc"
        @test physical(particles, :Masses) ≈ 1e10 / h0 * u"Msun"
        @test physical(particles, :Velocities) ≈ sqrt(a) * u"km/s"
        @test physical(particles, :Potential) ≈ 1 / a * u"(km/s)^2"
        @test physical(particles, :Density) ≈ 1e10 / h0 / (a / h0)^3 * u"Msun/kpc^3"
        @test physical(particles, :SubfindVelDisp) ≈ 1u"km/s"
        @test physical(particles, :GFM_WindDMVelDisp) ≈ 1u"km/s"
        @test physical(particles, :GFM_AGNRadiation) ≈ 1 / 4π * u"erg/s/cm^2"
        gauss = 1u"Gauss"
        @test physical(particles, :MagneticField) ≈ h0 / a^2 * 2.6015e-6gauss rtol = 1e-4
        @test physical(particles, :MagneticFieldDivergence) ≈ sqrt(4π) * h0^3 / a^3 * 2.6015e-6gauss / u"kpc" rtol =
            1e-4
        @test physical(particles, :BH_Pressure) ≈
              1e10 / h0 * u"Msun" / (1u"kpc" / h0) / (1u"kpc" / 1u"km/s" / h0)^2 / a^3
        for (c, props) in (
            (particles, (:BH_Mdot, :BH_MdotBondi, :BH_MdotEddington)),
            (halos, (:GroupBHMdot,)),
            (subhalos, (:SubhaloBHMdot,)),
        )
            for prop in props
                @test physical(c, prop) ≈ 1e10u"Msun" / (1u"kpc" / 1u"km/s")
                @test c.units[prop][2] == u"Msun/yr"
            end
        end
        @test physical(particles, :BH_CumEgyInjection_QM) ≈
              1e10 / h0 * u"Msun" * (a / h0 * u"kpc")^2 / (1u"kpc" / 1u"km/s" / h0)^2
        comoving(c, prop) = conversion(c, prop; h0, z, units=:comoving)
        for (c, prop) in
            ((particles, :MagneticField), (subhalos, :SubhaloBfldDisk), (subhalos, :SubhaloBfldHalo))
            @test c.units[prop][2] == u"Gauss"
            # the square root of the unit of pressure in CGS units
            @test ustrip(u"Gauss", physical(c, prop)) ≈
                  h0 / a^2 * sqrt(ustrip(u"erg/cm^3", 1e10u"Msun*(km/s)^2/kpc^3")) rtol = 1e-6
            @test comoving(c, prop) ≈ a^2 * physical(c, prop)
        end
        @test particles.units[:MagneticFieldDivergence][2] == u"Gauss/kpc"
        @test comoving(particles, :MagneticFieldDivergence) ≈
              a^3 * physical(particles, :MagneticFieldDivergence)
        for prop in (:BH_CumEgyInjection_QM, :BH_CumEgyInjection_RM)
            @test particles.units[prop][2] == u"Msun*(km/s)^2"
        end
        @test particles.units[:BH_Pressure][2] == particles.units[:BH_BPressure][2]
        # the scalings that the files of TNG50-2 have as attributes of the gas pressure
        @test ustrip(u"erg/cm^3", physical(particles, :Pressure)) ≈ h0^2 / a^3 * 6.769911178294544e-12 rtol =
            1e-3
        @test physical(particles, :BH_Pressure) == physical(particles, :Pressure)
        @test physical(halos, :GroupVel) ≈ 1 / a * u"km/s"
        @test physical(halos, :Group_R_Mean200) ≈ a / h0 * u"kpc"
        for prop in (:SubhaloVel, :SubhaloVelDisp, :SubhaloVmax)
            @test physical(subhalos, prop) ≈ 1u"km/s"
            @test conversion(subhalos, prop; h0, z, units=:comoving) ≈ 1 / a * u"km/s"
        end
        @test physical(subhalos, :SubhaloSpin) ≈ 1 / h0 * u"kpc*km/s"
        @test subhalos.units[:SubhaloOrigHaloId] == (nothing, nothing)
    end

    @testset "Config" begin
        types = IR.default_particle_types()
        config = IllustrisReaderConfig(; name="Box", particle_types=types)
        @test particle_types(config) == [:gas, :dm, :tracers, :stars, :bh]
        # the config holds a copy
        delete!(types, :bh)
        @test haskey(config.particle_types, :bh)
        @test sprint(show, config) == "Config for Box"
        @test sprint(show, MIME("text/plain"), config) == "Config for Box"
        for props in (particle_properties, halo_properties, subhalo_properties)
            @test any(row -> :pos in row.identifiers, props(config))
        end
        @test_throws "has to have the positions :pos" IllustrisReaderConfig(;
            name="Box",
            particle_config=ConfigManager.PropertyConfig{String}(),
        )
    end

    @testset "Simulation" begin
        sim = mock_simulation()
        @test CRB.get_name(sim) == "Box"
        @test CRB.get_dir(sim) == MOCKDIR
        @test sprint(show, sim) == sprint(show, MIME("text/plain"), sim) == "Simulation: Box"
        @test isperiodic(sim)
        @test is_cosmological(sim)
        @test !has_tree(sim)

        c = cosmology(sim)
        @test c.h == MOCK_H0
        @test c.Ω_m == 0.3
        @test c.Ω_r == 0

        @test boxlengths(sim; units=:sim) == fill(MOCK_BOXSIZE, 3)
        @test boxcorners(sim) == (zeros(3), fill(1000.0, 3))
        @test boxlengths(sim; unitful=true) == fill(1000.0u"kpc", 3)
        @test boxlengths(get_snapshot(sim, 98)) == fill(500.0, 3)
        @test_throws "not units=:physical" boxlengths(sim; units=:physical)

        # the name is the one of the given directory, also if it is a symbolic link
        link = joinpath(realtempdir(), "TNG50-1")
        symlink(MOCKDIR, link)
        for dir in (link, link * "/")
            linked = IllustrisSimulation(dir)
            @test CRB.get_name(linked) == "TNG50-1"
            @test CRB.get_dir(linked) == MOCKDIR
        end

        config = CRB.get_config(sim)
        @test IllustrisSimulation(config, link) == sim
        @test CosmoSimulation(config, link) == sim
        other = write_mockdata(realtempdir())
        @test_throws "the config belongs to the simulation in" IllustrisSimulation(config, other)
        @test_throws "there is no directory" IllustrisSimulation(joinpath(MOCKDIR, "output"))
    end

    @testset "Snapshots" begin
        sim = mock_simulation()
        ids(snaps) = [get_snapshotid(s) for s in snaps]
        @test ids(snapshots(sim)) == [97, 98, 99]
        @test ids(snapshots(sim; rev=true)) == [99, 98, 97]
        @test ids(snapshots(sim; forcesnap=true)) == [98, 99]
        @test ids(snapshots(sim; forcesub=true)) == [97, 98, 99]
        @test nsnapshots(sim) == 3
        # changing the returned vector does not change the snapshots of the simulation
        empty!(snapshots(sim))
        @test nsnapshots(sim) == 3

        s = get_snapshot(sim, 98)
        @test s isa IllustrisSnapshot
        @test get_simulation(s) == sim
        @test s.snapbase == joinpath(MOCKDIR, "output", "snapdir_098", "snap_098")
        @test s.subbase == joinpath(MOCKDIR, "output", "groups_098", "fof_subhalo_tab_098")
        @test has_snapdata(s) && has_subdata(s)
        @test !has_snapdata(get_snapshot(sim, 97))
        @test_throws "snapshot 96 of Box has no particle files or group catalog" get_snapshot(sim, 96)
        @test_throws "snapshot 100 of Box" get_snapshot(sim, 100)

        @test get_snapshotid(get_first_snapshot(sim)) == 97
        @test get_snapshotid(get_first_snapshot(sim; forcesnap=true)) == 98
        @test get_snapshotid(get_last_snapshot(sim)) == 99
        @test get_snapshotid(prev_snapshot(s)) == 97
        @test isnothing(prev_snapshot(s; forcesnap=true))
        @test get_snapshotid(next_snapshot(s)) == 99
        @test isnothing(prev_snapshot(get_first_snapshot(sim)))
        @test isnothing(next_snapshot(get_last_snapshot(sim)))

        @test redshift.(snapshots(sim)) == [3.0, 1.0, 0.0]
        @test get_nearest_snapshot(sim, 0.9) == s
        @test get_nearest_snapshot(sim; time=simulation_time(s)) == s

        @test s == get_snapshot(sim, 98)
        @test hash(s) == hash(get_snapshot(sim, 98))
        @test s != next_snapshot(s)
        @test s != get_snapshot(mock_simulation(), 98)

        @test sprint(show, s) == "Snapshot 98 of Box"
        @test sprint(show, MIME("text/plain"), s) ==
              "Snapshot 98 of Box at z = 1.0\n available: particle data and group catalog"
        @test endswith(sprint(show, MIME("text/plain"), prev_snapshot(s)), "available: group catalog")

        @test :Coordinates in CRB.property_identifiers(s, :pos)
        @test :GroupPos in CRB.property_identifiers(s, :pos, Halo)
        @test :SubhaloPos in CRB.property_identifiers(s, :pos, Subhalo)
        @test CRB.property_identifiers(s, :unknown) == [:unknown]
    end

    @testset "Files are looked for only for the requested snapshots" begin
        sim = mock_simulation()
        found() = sort!(collect(keys(CRB.get_config(sim).cache.snapshots.entries)))
        get_last_snapshot(sim)
        @test found() == [99]
        get_snapshot(sim, 97)
        @test found() == [97, 99]
        snapshots(sim)
        @test found() == [97, 98, 99]
    end

    @testset "Snapshots without files" begin
        dir = realtempdir()
        # directories without files, and with other names
        foreach(
            name -> mkpath(joinpath(dir, "output", name)),
            ("snapdir_000", "groups_000", "snapdir_1", "rates"),
        )
        sim = IllustrisSimulation(dir; name="Empty")
        @test isempty(snapshots(sim))
        @test_throws "Empty has no snapshots with the requested files" get_last_snapshot(sim)
        # snapshots written later are found once the cache is cleared
        write_mockdata(dir)
        @test isempty(snapshots(sim))
        @test IR.clear_cache!(sim) === sim
        @test nsnapshots(sim) == 3
    end

    @testset "Halos and subhalos" begin
        sim = mock_simulation()
        h0 = MOCK_H0
        s = get_snapshot(sim, 98) # z = 1
        types = ((Halo, read_halos, MOCK_HALOS), (Subhalo, read_subhalos, MOCK_SUBHALOS))

        @testset "Reading all or by ID: $H" for (H, read_all, data) in types
            c = CRB.get_config(sim)
            fields = collect(keys(data))
            props = Symbol.(fields)
            n = length(first(values(filter(p -> ndims(p.second) == 1, data))))
            for ids in (nothing, [n - 1, 0], [1, n - 1, 1, 0], [1], Int32[0], 0:(n - 1), Int[])
                args = isnothing(ids) ? () : (ids,)
                hs = read_all(s, props, args...; units=:sim)
                inds = something(ids, 0:(n - 1)) .+ 1
                @test hs.id == inds .- 1
                @test hs.id isa Vector{Int}
                for (prop, field) in zip(props, fields)
                    vals = data[field]
                    expected = ndims(vals) == 1 ? vals[inds] : vals[:, inds]
                    @test hs[prop] == expected
                    @test eltype(hs[prop]) == eltype(vals)
                end
            end
            # single halos have the same values in all units
            for units in (:sim, :comoving, :physical), unitful in (false, true)
                hs = read_all(s, props; units, unitful)
                for (k, h) in enumerate(hs), prop in props
                    @test h isa H
                    val = hs[prop]
                    @test read_prop(h, prop; units, unitful) ≈ (ndims(val) == 1 ? val[k] : val[:, k])
                end
            end
            @test read_all(s, Symbol[]).id == 0:(n - 1)
            @test read_all(s, [:id], [1]).id == [1]
        end

        @testset "Units and names" begin
            a = 1 / 2
            halos = read_halos(s, [:pos, :GroupPos, :m200_crit, :vel, :nsub, :GroupLenType])
            @test halos.pos ≈ MOCK_HALOS["GroupPos"] .* a ./ h0
            @test halos.GroupPos === halos.pos
            @test halos.m200_crit ≈ MOCK_HALOS["Group_M_Crit200"] .* 1e10 ./ h0
            @test halos.vel ≈ MOCK_HALOS["GroupVel"] ./ a
            @test eltype(halos.nsub) == Int32
            @test halos.GroupLenType[:stars, :] == [9, 5, 0]
            @test read_prop(Halo(s, 1), :GroupLenType)[:dm] == 15
            @test read_halos(s, :pos; units=:comoving).pos ≈ MOCK_HALOS["GroupPos"] ./ h0
            @test read_prop(Subhalo(s, 3), :SubhaloVmax; unitful=true) ≈ 150u"km/s"
        end

        @testset "Relations" begin
            haloids(halos) = CRB.get_id.(halos)
            @test haloids(get_subhalos(Halo(s, 0))) == 0:2
            @test haloids(get_subhalos(Halo(s, 1))) == 3:4
            @test isempty(get_subhalos(Halo(s, 2)))
            @test get_subhalos(Halo(s, 2)) isa Vector{<:Subhalo}
            @test get_main_subhalo(Halo(s, 1)) == Subhalo(s, 3)
            @test isnothing(get_main_subhalo(Halo(s, 2)))
            @test [CRB.get_id(get_halo(Subhalo(s, id))) for id in 0:4] == [0, 0, 0, 1, 1]
            @test isnothing(get_parent_subhalo(Subhalo(s, 0)))
            @test get_parent_subhalo(Subhalo(s, 2)) == Subhalo(s, 1)
            @test isnothing(get_parent_subhalo(Subhalo(s, 3)))
            @test get_parent_subhalo(Subhalo(s, 4)) == Subhalo(s, 3)
            @test is_main_subhalo(Subhalo(s, 3))
            @test !is_main_subhalo(Subhalo(s, 4))
        end

        @testset "Available properties" begin
            @test has_prop(Halo(s, 1), :mtot)
            @test !has_prop(Halo(s, 1), :sfr) # not in the files
            @test !has_prop(Halo(s, 1), :unknown)
            @test has_prop(Subhalo(s, 4), :SubhaloMass)
            @test_throws "halos in the group catalog of Snapshot 98 of Box do not have the field GroupSFR" read_halos(
                s,
                [:sfr],
            )
            @test_throws "do not have the field GroupSFR" read_prop(Halo(s, 1), :sfr)
            @test_throws ":unknown is not in the config" read_subhalos(s, [:unknown])
            @test_throws ":unknown is not in the config" read_prop(Halo(s, 1), :unknown)
        end

        @testset "IDs that do not exist" begin
            for id in (-1, 3)
                @test_throws "the halo ID $id is outside of the IDs 0:2" read_halos(s, [:pos], [0, id])
                @test_throws "the halo ID $id is outside of the IDs 0:2" read_prop(Halo(s, id), :pos)
                @test_throws "the halo ID $id is outside of the IDs 0:2" has_prop(Halo(s, id), :pos)
            end
            @test_throws "the subhalo ID 5 is outside of the IDs 0:4" get_halo(Subhalo(s, 5))
            @test_throws "has to be an integer" read_halos(s, [:pos], [1.0])
        end

        @testset "Snapshot without halos" begin
            empty = get_snapshot(sim, 97)
            halos = read_halos(empty, [:pos, :GroupLenType, :mtot])
            @test iszero(length(halos))
            @test halos.id == Int[]
            @test size(halos.pos) == (3, 0)
            @test size(halos.GroupLenType) == (6, 0)
            @test halos.mtot isa Vector{Float32}
            @test iszero(length(read_subhalos(empty, [:SubhaloPos], Int[])))
        end

        @testset "Offsets file" begin
            dir = write_mockdata(realtempdir())
            offsets(id) = joinpath(dir, "postprocessing", "offsets", "offsets_0$id.hdf5")
            # the headers of the group catalog are read without the offsets file
            rm(offsets(98))
            # the wrong number of files, and wrong offsets
            h5open(offsets(99), "w") do f
                f["FileOffsets/Group"] = [0, 1]
                f["FileOffsets/Subhalo"] = [0, 2, 5]
            end
            h5open(offsets(97), "w") do f
                f["FileOffsets/Group"] = [0, 1, 1]
                f["FileOffsets/Subhalo"] = [0, 2, 5]
            end
            sim = IllustrisSimulation(dir; name="Box")
            s98 = get_snapshot(sim, 98)
            starts = IR._catalog_starts(s98)
            @test starts.halos == [0, 1, 1, 3]
            @test starts.subhalos == [0, 2, 5, 5]
            @test read_halos(s98, [:pos]).pos == read_halos(s, [:pos]).pos
            @test_throws "are for 2 files, but the group catalog has 3" read_halos(
                get_last_snapshot(sim),
                [:pos],
            )
            @test_throws "do not match its 0 halos" read_halos(get_snapshot(sim, 97), [:pos])
            # offsets that do not match the numbers of halos in the files
            h5open(offsets(99), "w") do f
                f["FileOffsets/Group"] = [0, 2, 2]
                f["FileOffsets/Subhalo"] = [0, 2, 5]
            end
            IR.clear_cache!(sim)
            @test_throws "the field GroupPos has 1 instead of 2 halos in the file" read_halos(
                get_last_snapshot(sim),
                [:pos],
            )
        end

        @testset "Snapshot without group catalog" begin
            dir = write_mockdata(realtempdir())
            rm(joinpath(dir, "output", "groups_099"); recursive=true)
            snap = get_last_snapshot(IllustrisSimulation(dir; name="Box"))
            @test_throws "Snapshot 99 of Box has no group catalog" read_halos(snap, [:pos])
            @test_throws "Snapshot 99 of Box has no group catalog" read_prop(Halo(snap, 0), :pos)
        end

        @testset "Simulation without halos" begin
            dir = write_mockdata(realtempdir())
            foreach(id -> rm(joinpath(dir, "output", "groups_0$id"); recursive=true), 98:99)
            snap = get_snapshot(IllustrisSimulation(dir; name="Box"), 97)
            @test isempty(read_halos(snap, [:id]).id)
            @test_throws "there are no halos from which to get the types" read_halos(snap, [:pos])
        end
    end

    @testset "Runs" begin
        tngdir = realtempdir()
        for name in ("TNG50-1", "TNG50-4-Dark", "TNG100-3", "TNG300-2")
            symlink(MOCKDIR, joinpath(tngdir, name))
        end
        withenv("TNG_DIR" => tngdir) do
            @test IR.get_tng_dir() == tngdir
            for (sim, name) in (
                (TNG50(), "TNG50-1"),
                (TNG50(4, :dm), "TNG50-4-Dark"),
                (TNG100(3), "TNG100-3"),
                (TNG300(2), "TNG300-2"),
            )
                @test sim isa IllustrisSimulation
                @test CRB.get_name(sim) == name
            end
            @test TNG50(4, :dark) === TNG50(4, :dm)
            sim = TNG50()
            @test TNG50(1) === sim
            IR.clear_runs!()
            @test TNG50() !== sim
            @test_throws "there is no directory" TNG50(2)
        end
        @test CRB.get_dir(TNG50(2; dir=MOCKDIR)) == MOCKDIR
        @test_throws "resolution level of TNG100 has to be between 1 and 3" TNG100(4)
        @test_throws "has to be :bao or :dm" TNG50(1, :gas)
        withenv("TNG_DIR" => "/path/to/nowhere") do
            @test_throws "TNG_DIR is \"/path/to/nowhere\"" TNG50()
        end
        home = realtempdir()
        withenv("TNG_DIR" => nothing, "HOME" => home) do
            @test_throws "set the environment variable TNG_DIR" TNG50()
            mkdir(joinpath(home, "sims.TNG"))
            @test IR.get_tng_dir() == joinpath(home, "sims.TNG")
        end
    end
end
