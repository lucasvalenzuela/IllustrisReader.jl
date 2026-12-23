using IllustrisReader
using Random: Xoshiro
using Test
using FillArrays: Fill
using HDF5: attributes, delete_attribute, delete_object, h5open
using Aqua
using ExplicitImports
using JET
using OffsetArrays: OffsetVector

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
# The fields of Illustris and TNG-Cluster that TNG50 does not have.
const ILLUSTRIS_PARTICLE_FIELDS =
    ["NumTracers", "SmoothingLength", "Volume", "BH_Mass_bubbles", "BH_Mass_ini", "HostHaloMass"]
const CLUSTER_HALO_FIELDS = split("""
    GroupContaminationFracByMass GroupContaminationFracByNumPart GroupOffsetType GroupOrigHaloID GroupPrimaryZoomTarget
    TracerLengthType TracerOffsetType""")
const CLUSTER_SUBHALO_FIELDS =
    ["SubhaloOffsetType", "SubhaloOrigHaloID", "TracerLengthType", "TracerOffsetType"]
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

        for kind in (:illustris, :zoom)
            configs = (
                IR.default_particle_config(kind),
                IR.default_halo_config(kind),
                IR.default_subhalo_config(kind),
            )
            fields =
                kind === :zoom ? (["AllowRefinement"], CLUSTER_HALO_FIELDS, CLUSTER_SUBHALO_FIELDS) :
                (ILLUSTRIS_PARTICLE_FIELDS, String[], String[])
            for (c, tngfields, newfields) in
                zip(configs, (TNG_PARTICLE_FIELDS, TNG_HALO_FIELDS, TNG_SUBHALO_FIELDS), fields)
                # Illustris has the mass of the halo of a black hole with another name
                names = kind === :illustris ? setdiff(tngfields, ["BH_HostHaloMass"]) : tngfields
                @test filter(field -> !ConfigManager.hasname(c, field), [names; newfields]) == []
                @test all(name -> c[Symbol(name)] == name, keys(c.props))
            end
        end
        illustris = IR.default_particle_config(:illustris)
        @test illustris[:mtot_halo_bh] == illustris[:BH_HostHaloMass] == "HostHaloMass"
        @test particles[:mtot_halo_bh] == particles[:HostHaloMass] == "BH_HostHaloMass"
        @test illustris.rownames[:zsfrac] == particles.rownames[:zsfrac][1:9]
        for (kind, name) in ((:tng, :none), (:illustris, :none), (:zoom, :bound1))
            @test IR.default_halo_config(kind).rownames[:LenType][3] === name
        end
        for f in (
            IR.default_particle_types,
            IR.default_particle_config,
            IR.default_halo_config,
            IR.default_subhalo_config,
        )
            @test_throws "has to be :tng, :illustris, or :zoom, but is :other" f(:other)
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
        @test physical(illustris, :SmoothingLength) ≈ a / h0 * u"kpc"
        @test physical(illustris, :Volume) ≈ (a / h0 * u"kpc")^3
        @test physical(illustris, :Volume) * physical(illustris, :Density) ≈ physical(illustris, :Masses)
        @test physical(particles, :Masses) ≈ 1e10 / h0 * u"Msun"
        @test physical(particles, :Velocities) ≈ sqrt(a) * u"km/s"
        # the scale factor at the formation of each star is not applied
        @test physical(particles, :BirthVel) == 1u"km/s"
        @test conversion(particles, :BirthVel; h0, z, units=:comoving) == 1u"km/s"
        @test physical(particles, :Potential) ≈ 1 / a * u"(km/s)^2"
        @test physical(particles, :Density) ≈ 1e10 / h0 / (a / h0)^3 * u"Msun/kpc^3"
        @test physical(particles, :SubfindVelDisp) ≈ 1u"km/s"
        @test physical(particles, :GFM_WindDMVelDisp) ≈ 1u"km/s"
        @test physical(particles, :GFM_AGNRadiation) ≈ 1 / 4π * u"erg/s/cm^2"
        gauss = 1u"Gauss"
        @test physical(particles, :MagneticField) ≈ h0 / a^2 * 2.6015e-6gauss rtol = 1e-4
        @test physical(particles, :MagneticFieldDivergence) ≈ sqrt(4π) * h0^2 / a^3 * 2.6015e-6gauss / u"kpc" rtol =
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
        # the magnetic pressure in CGS units is B^2 / 8π, and the files have MagneticField^2 / 8π
        @test ustrip(u"erg/cm^3", physical(particles, :BH_BPressure)) ≈
              ustrip(u"Gauss", physical(particles, :MagneticField))^2 rtol = 1e-6
        @test comoving(particles, :BH_BPressure) ≈ a^4 * physical(particles, :BH_BPressure)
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
        @test subhalos.units[:SubhaloOrigHaloID] == (nothing, nothing)
    end

    @testset "Config" begin
        types = IR.default_particle_types()
        config = IllustrisReaderConfig(; name="Box", particle_types=types)
        @test particle_types(config) == [:gas, :dm, :tracers, :stars, :wind, :bh]
        zoomtypes = [:gas, :dm, :bound1, :tracers, :stars, :wind, :bh]
        @test particle_types(IllustrisReaderConfig(; name="Box", kind=:zoom)) == zoomtypes
        @test_throws "has to be :tng, :illustris, or :zoom" IllustrisReaderConfig(; name="Box", kind=:other)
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
        for dir in (link, link * "/", link * "//", joinpath(link, ""))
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
            @test_throws "are for 2 files, but there are 3 files" read_halos(get_last_snapshot(sim), [:pos])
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

    @testset "Particles" begin
        sim = mock_simulation()
        h0 = MOCK_H0
        s = get_snapshot(sim, 98) # z = 1
        a = 1 / 2
        types = [:gas => 0, :dm => 1, :stars => 4, :wind => 4, :bh => 5]
        data = Dict(type => mock_particles(t) for (type, t) in types)
        lentypes = (Halo => MOCK_HALOS["GroupLenType"], Subhalo => MOCK_SUBHALOS["SubhaloLenType"])
        # the indices of `inds` that belong to the particle type, for the types that share the type in the files
        iswind = data[:stars]["GFM_StellarFormationTime"] .<= 0
        of_type(type, inds) =
            type === :stars ? filter(i -> !iswind[i], inds) :
            type === :wind ? filter(i -> iswind[i], inds) : inds
        # the 1-based indices of the particles of the halo in the snapshot
        function halo_inds(h, t)
            starts = _mock_halo_starts()[h isa Halo ? 1 : 2]
            len = (h isa Halo ? MOCK_HALOS["GroupLenType"] : MOCK_SUBHALOS["SubhaloLenType"])[t + 1, h.id + 1]
            return starts[t + 1, h.id + 1] .+ (1:len)
        end

        @testset "Snapshot" begin
            props = [:Coordinates, :ParticleIDs, :Velocities]
            pc = read_particles(s, [type => props for (type, _) in types]; units=:sim)
            @test CRB.get_units(pc) == (; units=:sim, unitful=false)
            for (type, _) in types, prop in props
                vals = data[type][String(prop)]
                @test pc[type][prop] == selectdim(vals, ndims(vals), of_type(type, axes(vals, ndims(vals))))
                @test eltype(pc[type][prop]) == eltype(data[type][String(prop)])
            end
            pc = read_particles(
                s,
                [:gas => [:pos, :Coordinates, :vel, :mass, :GFM_Metals], :dm => [:mass, :Masses]],
            )
            @test pc.gas.pos ≈ data[:gas]["Coordinates"] .* a ./ h0
            @test pc.gas.Coordinates === pc.gas.pos
            @test pc.gas.vel ≈ data[:gas]["Velocities"] .* sqrt(a)
            @test pc.gas.mass ≈ data[:gas]["Masses"] .* 1e10 ./ h0
            @test pc.gas.GFM_Metals[:He, 1] ≈ data[:gas]["GFM_Metals"][2, 1]
            # the header has the mass of the dark matter
            @test pc.dm.mass == pc.dm.Masses == Fill(0.5 * 1e10 / h0, 60)
            @test pc.dm.mass isa Fill
            @test read_particles(s, :dm, :mass; unitful=true).dm.mass isa Fill{<:Unitful.Mass}
            @test keys(read_particles(s, Pair{Symbol,Vector{Symbol}}[])) |> isempty
        end

        @testset "Some of the files" begin
            typeprops = [
                :gas => [:id, :pos, :mass],
                :dm => [:id, :mass],
                :stars => [:id],
                :wind => [:id, :a_form],
                :bh => [:id, :pos],
                :tracers => [:TracerID],
            ]
            all = read_particles(s, typeprops)
            parts = [read_particles(s, typeprops; files=[i]) for i in 0:2]
            select(files) = [reduce(vcat, [p[type].id for p in parts[files .+ 1]]) for (type, _) in types]
            ids(pc) = [pc[type].id for (type, _) in types]
            # the number of gas particles of the files, of which the second has none
            @test [length(p.gas.id) for p in parts] == MOCK_PARTICLE_NUMBERS[1, :]
            @test parts[1].gas.id == data[:gas]["ParticleIDs"][1:15]
            @test size(parts[2].gas.pos) == (3, 0)
            @test eltype(parts[2].gas.pos) == eltype(all.gas.pos)
            @test isempty(parts[1].tracers.TracerID) && parts[2].tracers.TracerID == 3001:3007
            @test parts[2].dm.mass isa Fill && length(parts[2].dm.mass) == 33
            for files in ([0, 1, 2], [0, 2], [2, 0], [1, 2, 0], 0:2:2, UInt8[2, 1])
                pc = read_particles(s, typeprops; files)
                @test ids(pc) == select(files)
                @test pc.gas.pos == reduce(hcat, [parts[i + 1].gas.pos for i in files])
                @test length(pc.dm.mass) == length(pc.dm.id)
            end
            @test ids(read_particles(s, typeprops; files=Set([2, 0]))) == select([0, 2])
            @test ids(read_particles(s, typeprops; files=2)) == select([0, 1])
            for files in (3, 10, UInt(3), 0:2)
                @test read_particles(s, typeprops; files) == all
            end
            @test read_particles(s; files=1).gas.id == parts[1].gas.id
            @test read_particles(s, :gas; files=1).gas.id == parts[1].gas.id
            @test read_particles(s, :gas, :id; files=1).gas.id == parts[1].gas.id
            for files in (true, [true], [1.0], 1.0)
                @test_throws "has to be an integer or a collection of integers" read_particles(
                    s,
                    typeprops;
                    files,
                )
            end
            for files in (0, -1, UInt(0), Int[])
                @test_throws "files selects no files of Snapshot 98 of Box" read_particles(
                    s,
                    typeprops;
                    files,
                )
            end
            @test_throws "selects a file more than once: [0, 0]" read_particles(s, typeprops; files=[0, 0])
            for files in ([1, 3], [-1])
                @test_throws "but Snapshot 98 of Box has the files 0 to 2" read_particles(s, typeprops; files)
            end
        end

        @testset "All properties" begin
            pc = read_particles(s)
            @test issetequal(keys(pc), [:gas, :dm, :tracers, :stars, :wind, :bh])
            @test issetequal(keys(pc.gas), [:pos, :id, :vel, :mass, :GFM_Metals, :rho])
            @test issetequal(keys(pc.dm), [:pos, :id, :vel, :mass])
            @test pc.tracers.TracerID == 3001:3007
            gas = read_particles(s, :gas)
            @test only(keys(gas)) == :gas
            @test gas.gas == pc.gas
        end

        @testset "Particles by ID" begin
            ids = [data[:gas]["ParticleIDs"][[30, 2]]; data[:stars]["ParticleIDs"][3]]
            pc = read_particles(
                s,
                [:gas => [:pos, :id], :dm => [:mass, :vel], :stars => [:mass]],
                ids;
                units=:sim,
            )
            @test pc.gas.id == data[:gas]["ParticleIDs"][[2, 30]]
            @test pc.gas.pos == data[:gas]["Coordinates"][:, [2, 30]]
            @test isempty(pc.dm.mass)
            @test pc.dm.vel isa Matrix{Float32}
            @test size(pc.dm.vel) == (3, 0)
            @test pc.stars.mass == data[:stars]["Masses"][[3]]
            @test_throws "IDs of the particles have to be integers" read_particles(s, [:gas => [:pos]], [1.0])
        end

        @testset "Tracers by the IDs of their parents" begin
            s99 = get_snapshot(sim, 99)
            data_tracers = mock_particles(3)
            tracers = IR.read_tracers(s99, [:TracerID, :ParentID], [6, 1, 500, 3, 3])
            @test tracers isa Particles
            @test getfield(tracers, :type) === :tracers
            @test tracers.TracerID == data_tracers["TracerID"][[1, 3, 6]]
            @test tracers.ParentID == [1, 3, 6]
            @test eltype(tracers.TracerID) == UInt64
            @test IR.read_tracers(s99, [:TracerID], UInt64[7]).TracerID == data_tracers["TracerID"][[7]]
            for ids in (Int[], [500])
                @test IR.read_tracers(s99, [:TracerID], ids).TracerID == UInt64[]
            end
            @test_throws "have to be integers, but one is 1.5" IR.read_tracers(s99, [:TracerID], Any[1, 1.5])
            @test_throws "do not have the field Coordinates" IR.read_tracers(s99, [:pos], [1])
        end

        @testset "Cuboid" begin
            L = MOCK_BOXSIZE
            # around halo 1 at the border of the box, given across the border on both sides
            for center in ([499.0, 1.0, 250.0], [-1.0, 501.0, 250.0]), shift_to_center in (false, true)
                lower, upper = center .- 12, center .+ [12, 11, 13]
                mid = (lower .+ upper) ./ 2
                pc = CRB.read_particles_in_cuboid(
                    s,
                    [:gas => [:id], :dm => [:pos, :id, :mass]],
                    lower,
                    upper;
                    units=:sim,
                    shift_to_center,
                )
                for (type, d) in ((:gas, data[:gas]), (:dm, data[:dm]))
                    pos = d["Coordinates"]
                    # all periodic images of the particles
                    images = [pos .+ L .* [i, j, k] for i in -1:1 for j in -1:1 for k in -1:1]
                    inside(p) = vec(all(lower .<= p .<= upper; dims=1))
                    inds = findall(reduce(.|, inside.(images)))
                    @test pc[type].id == d["ParticleIDs"][inds]
                    type === :gas && continue
                    @test !isempty(inds)
                    expected = reduce(hcat, [only(p[:, i] for p in images if inside(p)[i]) for i in inds])
                    @test pc.dm.pos ≈ (shift_to_center ? expected .- mid : expected)
                end
                @test pc.dm.mass == Fill(0.5, length(pc.dm.id))
            end
            everything = CRB.read_particles_in_cuboid(s, [:gas => [:id]], zeros(3), fill(L, 3); units=:sim)
            @test everything.gas.id == data[:gas]["ParticleIDs"]
            nothing_inside =
                read_particles(s, [:gas => [:pos]], CosmoSphere([250.0, 60.0, 10.0], 1.0); units=:sim)
            @test size(nothing_inside.gas.pos) == (3, 0)
            cuboid(lower, upper) = CRB.read_particles_in_cuboid(s, [:gas => [:id]], lower, upper)
            @test_throws "has to be at most the upper right corner" cuboid(ones(3), zeros(3))
            @test_throws "have to have 3 coordinates" cuboid(zeros(2), ones(2))
            # both identifiers of the positions, which are translated once
            pos = CRB.read_particles_in_cuboid(
                s,
                [:dm => [:pos, :Coordinates]],
                [480.0, -20.0, 230.0],
                [520.0, 20.0, 270.0];
                units=:sim,
                shift_to_center=true,
            ).dm
            @test !isempty(pos.pos) && all(abs.(pos.pos) .<= 20)
            @test pos.Coordinates === pos.pos
            # the largest distance of the center from the box, for which all particles are closest to it
            border =
                CRB.read_particles_in_cuboid(s, [:dm => [:pos]], fill(-L, 3), zeros(3); units=:sim).dm.pos
            @test size(border, 2) == 60 && all(-L .<= border .<= 0)
            @test_throws "is more than half a box length outside of the box" CRB.read_particles_in_cuboid(
                s,
                [:dm => [:pos]],
                fill(-L - 1, 3),
                zeros(3);
                units=:sim,
            )
        end

        @testset "Halo particles: $H $id" for (H, lens) in lentypes, id in 0:(size(lens, 2) - 1)
            h = H(s, id)
            props = [:Coordinates, :ParticleIDs]
            pc = CRB.read_halo_particles(h, [type => props for (type, _) in types]; units=:sim, unitful=false)
            for (type, t) in types
                inds = of_type(type, halo_inds(h, t))
                @test pc[type].ParticleIDs == data[type]["ParticleIDs"][inds]
                @test pc[type].Coordinates == data[type]["Coordinates"][:, inds]
            end
            # including the wind particles, in the order of the files
            ids = reduce(
                vcat,
                [data[type]["ParticleIDs"][halo_inds(h, t)] for (type, t) in types if type !== :wind],
            )
            @test read_particle_ids(h) == ids
            @test read_particle_ids(h) isa Vector{UInt64}
            # reading by halo is the same as selecting the particles by their IDs
            byids = read_particles(s, [:gas => [:id]], ids)
            @test read_particles!(h, [:gas => [:id]]).gas.id == byids.gas.id
        end

        @testset "Wind particles" begin
            masses, times = data[:stars]["Masses"], data[:stars]["GFM_StellarFormationTime"]
            pc = read_particles(s, [:wind => [:mass], :gas => [:id], :stars => [:mass, :a_form]]; units=:sim)
            @test pc.wind.mass == masses[[2, 9, 12, 15]]
            @test pc.stars.mass == masses[setdiff(1:15, [2, 9, 12, 15])]
            @test all(>(0), pc.stars.a_form)
            # the formation times are only returned on request
            @test only(keys(pc.wind)) == :mass
            @test pc.gas.id == data[:gas]["ParticleIDs"]
            @test read_particles(s, :wind, :a_form).wind.a_form == times[[2, 9, 12, 15]]
            ids = data[:stars]["ParticleIDs"]
            pc = read_particles(s, [:stars => [:id], :wind => [:id]], ids[[1, 2, 3]])
            @test (pc.stars.id, pc.wind.id) == (ids[[1, 3]], ids[[2]])
            # only stars, only wind particles, and neither
            pc = read_particles(s, [:stars => [:id], :wind => [:id]], ids[[1]])
            @test (pc.stars.id, pc.wind.id) == (ids[[1]], [])
            pc = read_particles(s, [:stars => [:id], :wind => [:id]], ids[[2]])
            @test (pc.stars.id, pc.wind.id) == ([], ids[[2]])
            pc = read_particles(s, [:stars => [:id], :wind => [:id]], [0])
            @test isempty(pc.stars.id) && isempty(pc.wind.id)
            @test pc.stars.id !== pc.wind.id
            types = IR.default_particle_types()
            ConfigManager.add_particle_type!(types, "PartType2", :wind, 3)
            @test_throws "the particle type :wind cannot be" IllustrisReaderConfig(;
                name="Box",
                particle_types=types,
            )
            types = delete!(IR.default_particle_types(), :stars)
            @test particle_types(IllustrisReaderConfig(; name="Box", particle_types=types)) ==
                  [:gas, :dm, :tracers, :bh]
        end

        @testset "Halo at the border of the box" begin
            h = read_particles!(Halo(s, 2), [:dm => [:pos, :mass]]; units=:sim, shift_to_center=true)
            @test size(h.dm.pos) == (3, 10)
            @test all(abs.(h.dm.pos) .<= 20)
            @test length(h.dm.mass) == 10
            h = read_particles!(
                Halo(s, 2),
                [:dm => [:pos]],
                CosmoSphere(15.0);
                units=:sim,
                shift_to_center=true,
            )
            @test 0 < size(h.dm.pos, 2) < 10
            h = read_particles!(Halo(s, 2), [:dm => [:id]], 25.0; units=:sim, readall=true)
            @test issubset(data[:dm]["ParticleIDs"][halo_inds(Halo(s, 2), 1)], h.dm.id)
            # a halo without stars
            @test isempty(read_particles!(Halo(s, 2), [:stars => [:mass]]).stars.mass)
        end

        @testset "CosmoReaderBase interface" begin
            CRB.test_interface(
                sim;
                snapshotid=98,
                typeprops=[:dm => [:mass], :gas => [:vel, :GFM_Metals], :stars => [:mass], :wind => [:mass]],
                haloid=1,
                subhaloid=1,
                haloprops=[:mtot, :GroupLenType],
                subhaloprops=[:SubhaloMass, :SubhaloVmax],
            )
            CRB.test_interface(
                sim;
                snapshotid=99,
                typeprops=[:dm => [:Coordinates, :ParticleIDs, :mass]],
                haloid=2,
                subhaloid=3,
            )
        end

        @testset "Invalid requests" begin
            @test_throws "the particle type :unknown is not in the config" read_particles(s, :unknown)
            @test_throws "the particle type :unknown is not in the config" read_particles(
                s,
                [:unknown => [:pos]],
            )
            @test_throws ":unknown is not in the config" read_particles(s, :gas, :unknown)
            @test_throws "have to be a vector of Symbols" read_particles(s, [:gas => :pos])
            @test_throws "appears more than once" read_particles(s, [:gas => [:pos], :gas => [:id]])
            @test_throws ":dm particles of Snapshot 98 of Box do not have the field Density" read_particles(
                s,
                :dm,
                :rho,
            )
            @test_throws "do not have the field Coordinates" read_particles(s, :tracers, :pos)
            @test_throws "Snapshot 97 of Box has no particle files" read_particles(
                get_snapshot(sim, 97),
                :gas,
                :pos,
            )
            @test_throws "the halo ID 3 is outside of the IDs 0:2" read_particle_ids(Halo(s, 3))
            tracers = :tracers => [:TracerID]
            for h in (Halo(s, 0), Subhalo(s, 0)), typeprops in ([tracers], [:gas => [:id], tracers])
                @test_throws "the tracers of a halo of Snapshot 98 of Box cannot be read directly" read_particles!(
                    h,
                    typeprops,
                )
            end
        end

        @testset "Particle types missing from the config" begin
            types = IR.default_particle_types()
            delete!(types, :dm)
            box = IllustrisSimulation(write_mockdata(realtempdir()); name="Box", particle_types=types)
            halo = Halo(get_snapshot(box, 99), 0)
            @test_throws "particles of type 1, which is not in the config of the simulation" read_particle_ids(
                halo,
            )
            @test length(read_particles!(halo, [:gas => [:id]]).gas.id) == 20
        end

        @testset "Values of halos in blocks" begin
            dir = write_mockdata(realtempdir())
            box = IllustrisSimulation(dir; name="Box")
            snap = get_snapshot(box, 99)
            ids = read_particle_ids(Halo(snap, 0))
            node = get_tree_node(Subhalo(snap, 0))
            offsets = joinpath(dir, "postprocessing", "offsets", "offsets_099.hdf5")
            mv(offsets, offsets * ".moved")
            # the offsets of the other halos were read with the ones of the first halo
            @test read_particle_ids(Halo(snap, 0)) == ids
            @test read_particle_ids(Halo(snap, 1)) == read_particle_ids(Halo(get_snapshot(sim, 99), 1))
            @test get_tree_node(Subhalo(snap, 0)) == node
            IR.clear_cache!(box)
            mv(offsets * ".moved", offsets)
            @test read_particle_ids(Halo(snap, 0)) == ids

            file = joinpath(dir, "values.hdf5")
            nrows = IR._HALO_BLOCK_ROWS
            vals = reshape(collect(1:(2 * (2nrows + 3))), 2, :)
            h5open(file, "w") do f
                f["matrix"] = vals
                f["vector"] = vals[1, :]
            end
            value(path, i) = IR._blockwise_value(f -> f[path], snap, file, path, i)
            for i in (1, 2, nrows, nrows + 1, 2nrows, 2nrows + 1, 2nrows + 3)
                @test value("matrix", i) == vals[:, i]
                @test value("vector", i) == vals[1, i]
            end
            IR.clear_cache!(box)
            @test_throws "has only $(2nrows + 3) values" value("vector", 2nrows + 4)
        end

        @testset "Blocks used last" begin
            c = IR.BlockCache{Int,Int}(1, 2)
            computed = Int[]
            get_block(k) = IR._cached!(() -> (push!(computed, k); 10k), c, k)
            @test [get_block(k) for k in (1, 2, 1, 3, 1, 2)] == [10, 20, 10, 30, 10, 20]
            @test computed == [1, 2, 3, 2]
            @test length(c.blocks) == 2
        end

        @testset "Arrays with other indices" begin
            s99 = get_snapshot(sim, 99)
            shifted(v) = OffsetVector(v, -3)
            for wrap in (shifted, v -> view(v, eachindex(v)))
                halos = read_halos(s99, wrap([:pos, :mtot]), wrap([2, 0]))
                @test halos.id == [2, 0]
                @test halos.pos == read_halos(s99, [:pos], [2, 0]).pos
                @test halos.mtot == read_halos(s99, [:mtot], [2, 0]).mtot

                pc = read_particles(
                    s99,
                    wrap([:gas => wrap([:id, :pos]), :stars => wrap([:id])]);
                    files=wrap([2, 0]),
                )
                expected = read_particles(s99, [:gas => [:id, :pos], :stars => [:id]]; files=[2, 0])
                @test pc.gas.id == expected.gas.id
                @test pc.gas.pos == expected.gas.pos
                @test pc.stars.id == expected.stars.id
                @test read_particles(s99, [:gas => [:pos]], wrap([1, 8])).gas.pos ==
                      read_particles(s99, [:gas => [:pos]], [1, 8]).gas.pos
                @test IR.read_tracers(s99, wrap([:TracerID]), wrap([2, 5])).TracerID ==
                      IR.read_tracers(s99, [:TracerID], [2, 5]).TracerID
            end
            nodes = [get_tree_node(Subhalo(s99, id)) for id in 4:-1:0]
            for prop in (:vmax, :pos)
                vals = read_prop(shifted(nodes), prop)
                @test last(axes(vals)) == axes(shifted(nodes), 1)
                @test parent(vals) == read_prop(nodes, prop) == read_prop(view(nodes, 1:5), prop)
            end
        end

        @testset "Several tasks" begin
            function work(sim, i)
                s = get_snapshot(sim, 99)
                halo, subhalo = Halo(s, i % 2), Subhalo(s, i % 5)
                read_particles!(halo, [:gas => [:pos], :stars => [:mass]])
                branch = main_branch(get_tree_node(subhalo))
                tracers = IR.read_tracers(halo, [:TracerID])
                return halo.gas.pos, halo.stars.mass, read_prop(branch, :vmax), tracers.TracerID
            end
            expected = [work(mock_simulation(), i) for i in 1:10]
            # each simulation starts without cached objects
            for _ in 1:5
                newsim = mock_simulation()
                @test fetch.([Threads.@spawn work(newsim, i) for i in 1:10]) == expected
            end
        end

        @testset "Files with different types" begin
            dir = write_mockdata(realtempdir())
            file = joinpath(dir, "output", "snapdir_099", "snap_099.0.hdf5")
            h5open(file, "r+") do f
                masses = read(f["PartType0/Masses"])
                delete_object(f, "PartType0/Masses")
                f["PartType0/Masses"] = Float64.(masses)
            end
            snap = get_snapshot(IllustrisSimulation(dir; name="Box"), 99)
            @test_throws "has the type Float32, not Float64" read_particles(snap, [:gas => [:mass]])

            # the halos 0 and 2 are in the first and last file
            h5open(joinpath(dir, "output", "groups_099", "fof_subhalo_tab_099.0.hdf5"), "r+") do f
                masses = read(f["Group/GroupMass"])
                delete_object(f, "Group/GroupMass")
                f["Group/GroupMass"] = Float64.(masses)
            end
            @test_throws "has the type Float32, not Float64" read_halos(snap, [:mtot])
            @test_throws "has the type Float32, not Float64" read_halos(snap, [:mtot], [0, 2])
            @test read_halos(snap, [:mtot], [2]).mtot isa Vector{Float32}

            trees = joinpath(dir, "postprocessing", "trees", "SubLink")
            nodes = [get_tree_node(Subhalo(snap, id)) for id in 0:4]
            files = unique(n.file for n in nodes)
            @test length(files) > 1
            h5open(joinpath(trees, "tree_extended.$(minimum(files)).hdf5"), "r+") do f
                vmax = read(f["SubhaloVmax"])
                delete_object(f, "SubhaloVmax")
                f["SubhaloVmax"] = Float64.(vmax)
            end
            @test_throws "has the type Float32, not Float64" read_prop(nodes, :vmax)
        end

        @testset "Offsets of the particles" begin
            dir = write_mockdata(realtempdir())
            file = joinpath(dir, "postprocessing", "offsets", "offsets_098.hdf5")
            box = IllustrisSimulation(dir; name="Box")
            snap = get_snapshot(box, 98)
            rm(file)
            # the headers of the particle files are read without the offsets file
            @test read_particles(snap, :gas, :id).gas.id == data[:gas]["ParticleIDs"]
            @test_throws "require the file $file" read_particle_ids(Halo(snap, 0))
            # particles of a halo that the snapshot does not have
            starts = _mock_halo_starts()[1]
            starts[1, 1] = 30
            h5open(joinpath(dir, "postprocessing", "offsets", "offsets_099.hdf5"), "r+") do f
                f["Group/SnapByType"][:, :] = starts
            end
            @test_throws "the particles 31:50 of type 0 of the halo 0 are not among the 35" read_particle_ids(
                Halo(get_snapshot(box, 99), 0),
            )
            # numbers of particles in the offsets file that the particle files do not have
            h5open(joinpath(dir, "postprocessing", "offsets", "offsets_099.hdf5"), "r+") do f
                f["FileOffsets/SnapByType"][1, 2] = 14
            end
            IR.clear_cache!(box)
            @test_throws "has 15 instead of 14 :gas particles in the file" read_particles(
                get_snapshot(box, 99),
                :gas,
                :id,
            )
        end

        @testset "Type without particles in the snapshot" begin
            dir = write_mockdata(realtempdir())
            function remove_stars(id)
                for i in 0:2
                    h5open(joinpath(dir, "output", "snapdir_0$id", "snap_0$id.$i.hdf5"), "r+") do f
                        haskey(f, "PartType4") && delete_object(f, "PartType4")
                        for (name, T) in (("NumPart_ThisFile", Int32), ("NumPart_Total", UInt32))
                            numbers = read(attributes(f["Header"])[name])
                            numbers[5] = 0
                            delete_attribute(f["Header"], name)
                            attributes(f["Header"])[name] = T.(numbers)
                        end
                    end
                end
                h5open(joinpath(dir, "postprocessing", "offsets", "offsets_0$id.hdf5"), "r+") do f
                    f["FileOffsets/SnapByType"][5, :] = zeros(Int, 3)
                end
            end
            remove_stars(98)
            box = IllustrisSimulation(dir; name="Box")
            stars = read_particles(get_snapshot(box, 98), :stars, [:pos, :mass]).stars
            @test size(stars.pos) == (3, 0)
            @test stars.mass isa Vector{Float32}
            @test isempty(keys(read_particles(get_snapshot(box, 98), :stars).stars))
            remove_stars(99)
            IR.clear_cache!(box)
            # as in simulations without baryons
            pc = read_particles(get_snapshot(box, 98))
            @test isempty(keys(pc.stars)) && isempty(keys(pc.wind))
            @test !isempty(pc.gas.id)
            @test_throws "has no :stars particles, and neither has Snapshot 99" read_particles(
                get_snapshot(box, 98),
                :stars,
                :pos,
            )
        end
    end

    @testset "Kinds of simulations" begin
        mocksim = mock_simulation()
        @testset "Illustris" begin
            dir = write_mockdata(realtempdir())
            snapdir = joinpath(dir, "output", "snapdir_099")
            for file in readdir(snapdir; join=true)
                h5open(file, "r+") do f
                    for name in intersect(("PartType0", "PartType4"), keys(f))
                        metals = read(f["$name/GFM_Metals"])
                        delete_object(f[name], "GFM_Metals")
                        f["$name/GFM_Metals"] = metals[1:9, :]
                    end
                end
            end
            sim = IllustrisSimulation(dir; name="Illustris", kind=:illustris)
            for type in (:gas, :stars)
                metals = read_particles(get_snapshot(sim, 99), type, :zsfrac)[type].zsfrac
                tngmetals = read_particles(get_snapshot(mocksim, 99), type, :zsfrac)[type].zsfrac
                @test size(metals, 1) == 9
                @test metals[:Fe, :] == tngmetals[:Fe, :]
            end
            sim = IllustrisSimulation(dir; name="Illustris")
            @test_throws "GFM_Metals has 9 values" read_particles(get_snapshot(sim, 99), :gas, :zsfrac)
        end

        @testset "Zoom" begin
            # the dark matter as the low-resolution type, whose masses are in the particle files
            dir = write_mockdata(realtempdir())
            swap(vals) = selectdim(vals, 1, [1, 3, 2, 4, 5, 6])
            function swap!(g, name)
                vals = collect(swap(read(g[name])))
                delete_object(g, name)
                g[name] = vals
            end
            for file in readdir(joinpath(dir, "output", "snapdir_099"); join=true)
                h5open(file, "r+") do f
                    h = attributes(f["Header"])
                    for name in ("NumPart_ThisFile", "NumPart_Total")
                        vals = collect(swap(read(h[name])))
                        delete_attribute(f["Header"], name)
                        h[name] = vals
                    end
                    foreach(name -> f["PartType2/$name"] = read(f["PartType1/$name"]), keys(f["PartType1"]))
                    delete_object(f, "PartType1")
                    f["PartType2/Masses"] = Float32.(read(f["PartType2/ParticleIDs"]))
                end
            end
            for file in readdir(joinpath(dir, "output", "groups_099"); join=true)
                h5open(file, "r+") do f
                    "GroupLenType" in keys(f["Group"]) && swap!(f["Group"], "GroupLenType")
                    "SubhaloLenType" in keys(f["Subhalo"]) && swap!(f["Subhalo"], "SubhaloLenType")
                end
            end
            h5open(joinpath(dir, "postprocessing", "offsets", "offsets_099.hdf5"), "r+") do f
                foreach(name -> swap!(f[name], "SnapByType"), ("FileOffsets", "Group", "Subhalo"))
            end

            sim = IllustrisSimulation(dir; name="Zoom", kind=:zoom)
            s, mocks = get_snapshot(sim, 99), get_snapshot(mocksim, 99)
            pc = read_particles(s, [:bound1 => [:id, :pos, :mass]]; units=:sim)
            dm = read_particles(mocks, [:dm => [:id, :pos]]; units=:sim).dm
            @test pc.bound1.id == dm.id && pc.bound1.pos == dm.pos
            @test pc.bound1.mass == dm.id
            for (h, mockh) in ((Halo(s, 1), Halo(mocks, 1)), (Subhalo(s, 3), Subhalo(mocks, 3)))
                @test read_particles!(h, [:bound1 => [:id]]).bound1.id ==
                      read_particles!(mockh, [:dm => [:id]]).dm.id
                @test read_particle_ids(h) == read_particle_ids(mockh)
            end
            @test read_prop(Halo(s, 0), :LenType)[:bound1] == 30
            @test !haskey(read_particles(s; files=1), :none) && haskey(read_particles(s), :bound1)
            @test_throws "the particle type :bound1 is not in the config" read_particles(mocks, :bound1, :id)
        end

        @testset "Tracers of halos" begin
            # The numbers of tracers of the halos and subhalos by type of parent (rows). The halo 0 is in the first file
            # of the group catalog, and the halos 1 and 2 are in the last one.
            halolens = Int32[3 2 0; 0 0 0; 0 0 0; 0 0 0; 2 1 0; 1 0 0]
            sublens = Int32[2 1; 0 0; 0 0; 0 0; 2 0; 1 0]
            starts(lens) = cumsum(lens; dims=2) .- lens
            ids(t, inds) = mock_particles(t)["ParticleIDs"][inds]
            # the parents of the tracers in the first and last file: gas, stars, and black holes
            parents = [[ids(0, [2, 7, 13]); ids(4, [5, 2]); ids(5, [1])], [ids(0, [25, 22]); ids(4, [11])]]
            tracerids = [1:6, 7:9]
            dir = write_mockdata(realtempdir())
            catalogfile(i) = joinpath(dir, "output", "groups_099", "fof_subhalo_tab_099.$i.hdf5")
            for (i, tracers) in ((0, 1), (1, nothing), (2, 2))
                h5open(joinpath(dir, "output", "snapdir_099", "snap_099.$i.hdf5"), "r+") do f
                    h = attributes(f["Header"])
                    for (name, n) in (
                        "NumPart_ThisFile" => isnothing(tracers) ? 0 : length(parents[tracers]),
                        "NumPart_Total" => 9,
                    )
                        numbers = read(h[name])
                        numbers[4] = n
                        delete_attribute(f["Header"], name)
                        h[name] = numbers
                    end
                    haskey(f, "PartType3") && delete_object(f, "PartType3")
                    isnothing(tracers) && return
                    f["PartType3/TracerID"] = collect(UInt64, tracerids[tracers])
                    f["PartType3/ParentID"] = parents[tracers]
                end
            end
            h5open(joinpath(dir, "postprocessing", "offsets", "offsets_099.hdf5"), "r+") do f
                f["FileOffsets/SnapByType"][4, :] = [0, 6, 6]
            end
            for (i, halos) in ((0, 1:1), (2, 2:3))
                h5open(catalogfile(i), "r+") do f
                    f["Group/TracerLengthType"] = halolens[:, halos]
                    f["Group/TracerOffsetType"] = Int64.(starts(halolens)[:, halos])
                    i == 0 || return
                    f["Subhalo/TracerLengthType"] = sublens
                    f["Subhalo/TracerOffsetType"] = Int64.(starts(sublens))
                end
            end
            newsnapshot() = get_snapshot(IllustrisSimulation(dir; name="Zoom", kind=:zoom), 99)
            s = newsnapshot()
            props = [:TracerID, :ParentID]
            for (H, id, expected) in (
                (Halo, 0, 1:6),
                (Halo, 1, 7:9),
                (Halo, 2, 1:0),
                (Subhalo, 0, [1, 2, 4, 5, 6]),
                (Subhalo, 1, [3]),
            )
                h = H(s, id)
                read_particles!(h, [:stars => [:id], :tracers => props, :gas => [:id], :wind => [:id]])
                @test h.tracers.TracerID == expected
                @test eltype(h.tracers.TracerID) == UInt64
                @test issubset(h.tracers.ParentID, read_particle_ids(h))
                found = IR.read_tracers(get_snapshot(h), props, read_particle_ids(h))
                @test sort(found.TracerID) == sort(h.tracers.TracerID)
                # the particles that the halo holds do not change
                h.gas[:mark] = h.gas.id
                @test IR.read_tracers(h, props).TracerID == found.TracerID
                @test haskey(h.gas, :mark) && haskey(h.particles, :tracers)
                h.tracers = IR.read_tracers(h, [:ParentID])
                @test h.tracers.ParentID == found.ParentID
                @test haskey(h.gas, :mark)
                @test h.gas.id == read_particles!(H(s, id), [:gas => [:id]]).gas.id
            end
            # the first halo in the last file, which has two tracers of gas cells
            h5open(f -> f["Group/TracerLengthType"][1, 1] = 3, catalogfile(2), "r+")
            @test_throws "the tracers 1:3 of the halo 1 are not among the 2 tracers" read_particles!(
                Halo(newsnapshot(), 1),
                [:tracers => props],
            )
            h5open(f -> f["Group/TracerLengthType"][1, 1] = 4, catalogfile(0), "r+")
            @test_throws "file 0 of Snapshot 99 of Zoom has 7 tracers in halos, but" read_particles!(
                Halo(newsnapshot(), 0),
                [:tracers => props],
            )
        end
    end

    @testset "Merger trees" begin
        sim = mock_simulation()
        h0 = MOCK_H0
        s98, s99 = get_snapshot(sim, 98), get_snapshot(sim, 99)

        @testset "$type" for type in (:sublink, :sublink_gal, :lhalotree)
            @test has_tree(sim; type)
            tree = get_tree(sim; type)
            @test get_tree(sim; type) === tree
            node = get_tree_node(tree, Subhalo(s99, 0))
            @test node == get_tree_node(Halo(s99, 0); type)
            # a tree that is read again is equal, but the trees of other types and simulations are not
            IR.clear_cache!(sim)
            newtree = get_tree(sim; type)
            @test newtree !== tree
            @test newtree == tree && hash(newtree) == hash(tree)
            newnode = get_tree_node(newtree, Subhalo(s99, 0))
            @test newnode == node && hash(newnode) == hash(node)
            @test allunique(get_tree(sim; type) for type in (:sublink, :sublink_gal, :lhalotree))
            @test get_tree(mock_simulation(); type) != tree
            @test sprint(show, node) == "Node of subhalo 0 of snapshot 99 in the $(sprint(show, tree))"

            # the subhalos of the nodes and the links between them
            nodes = [
                (n, trees[t], k) for trees in MOCK_TREES for t in eachindex(trees) for
                (k, n) in pairs(trees[t])
            ]
            for (n, mocktree, k) in nodes
                subhalo = Subhalo(get_snapshot(sim, n.snap), n.id)
                treenode = get_tree_node(tree, subhalo)
                @test get_subhalo(treenode) == subhalo
                links = mock_links(mocktree)
                for f in (
                    first_progenitor,
                    descendant,
                    next_progenitor_sibling,
                    first_halo_in_fof,
                    next_halo_in_fof,
                )
                    link = links[nameof(f)][k]
                    linked = f(treenode)
                    @test isnothing(linked) == iszero(link)
                    iszero(link) && continue
                    @test (get_snapshotid(linked), get_subhalo(linked).id) ==
                          (mocktree[link].snap, mocktree[link].id)
                end
            end
            @test first_progenitor(Subhalo(s99, 3); type) == Subhalo(s98, 3)
            @test collect(direct_progenitors(Subhalo(s99, 0); type)) == [Subhalo(s98, 0), Subhalo(s98, 2)]
            @test isnothing(first_progenitor(Subhalo(s99, 2); type))
            # the other subhalos of the halo are not among the nodes in the tree, which fof=true would require
            @test collect(halos_in_fof(node)) == [get_tree_node(tree, Subhalo(s99, id)) for id in 0:2]
            @test prev_halo_in_fof(get_tree_node(tree, Subhalo(s99, 2))) ==
                  get_tree_node(tree, Subhalo(s99, 1))

            # the names of the subhalos have precedence over the ones of the halos
            prog = first_progenitor(node)
            @test read_prop(prog, :pos; units=:sim) == MOCK_SUBHALOS["SubhaloPos"][:, 1]
            @test read_prop(prog, :pos) ≈ MOCK_SUBHALOS["SubhaloPos"][:, 1] ./ (2h0)
            @test read_prop(prog, :GroupPos; units=:comoving, unitful=true) ≈
                  MOCK_HALOS["GroupPos"][:, 1] ./ h0 .* u"kpc"
            @test read_prop(prog, :vmax) == 200
            @test read_prop(prog, :SubhaloMassType)[:stars] ≈ 1e10 / h0
            @test has_prop(node, :vmax) && has_prop(node, :GroupPos)
            # the config has the property, but not the tree; the halos have the same name for another field
            @test !has_prop(node, :vel) && !has_prop(node, :unknown)
            @test_throws "have no property :unknown" read_prop(node, :unknown)
            @test_throws "have no property :msub" read_prop([node, prog], :msub)

            columns = read_tree(Subhalo(s98, 2), [:vmax, :pos]; type, ids=true)
            @test Set(zip(columns.snapshotid, columns.subhaloid)) == Set([(99, 0), (98, 0), (98, 2)])
            @test get_subhalo(get_tree_node(columns, Subhalo(s98, 2))) == Subhalo(s98, 2)
            @test length(read_tree(Halo(s99, 1), [:vmax]; type, relations=())) == 2
            @test_throws "first_halo_in_fof cannot be read as columns" read_tree(
                Subhalo(s98, 2),
                [:vmax];
                type,
                relations=(:first_progenitor, :first_halo_in_fof),
            )
            @test_throws "the subhalo 4 of Snapshot 98 of Box is not in the" get_tree_node(
                tree,
                Subhalo(s98, 4),
            )
            @test_throws "the subhalo ID 5 is outside of the IDs 0:4" get_tree_node(tree, Subhalo(s99, 5))
            other = IllustrisSimulation(write_mockdata(realtempdir()); name="Other")
            @test_throws "is not a snapshot of the simulation" get_tree_node(
                tree,
                Subhalo(get_snapshot(other, 99), 0),
            )
            @test_throws "no nodes" read_prop(typeof(node)[], :pos)
            @test_throws "nodes of the same merger tree" CRB.read_prop_simunits(
                [node, get_tree_node(Subhalo(get_snapshot(other, 99), 0); type)],
                :pos,
            )
        end

        @testset "Properties of SubLink" begin
            node = get_tree_node(Subhalo(s99, 3))
            @test read_prop(node, :tree_mass; units=:sim) == 3.99f0
            @test read_prop(node, :tree_mass) ≈ 3.99f0 * 1e10 / h0
            @test read_prop(node, :SnapNum) == 99
            @test !has_prop(get_tree_node(Subhalo(s99, 3); type=:lhalotree), :tree_mass)
        end

        @testset "Redshifts of the snapshots" begin
            dir = write_mockdata(realtempdir())
            box = IllustrisSimulation(dir; name="Box")
            lhalotree = joinpath(dir, "postprocessing", "trees", "LHaloTree")
            files = readdir(lhalotree; join=true)
            position() = read_prop(first_progenitor(get_tree_node(Subhalo(get_snapshot(box, 99), 0))), :pos)
            pos = MOCK_SUBHALOS["SubhaloPos"][:, 1] ./ (2h0)
            # only the header of the last snapshot is read
            @test position() ≈ pos
            @test isnothing(IR._cached_value(IR._cache(box).params, 98))
            h5open(f -> f["Header/Redshifts"][100] = 0.1, first(files), "r+")
            IR.clear_cache!(box)
            @test_throws "do not have the redshift 0.0 of the Snapshot 99 of Box at the index 100" position()
            # the headers of the snapshots are read without LHaloTree
            foreach(rm, files)
            IR.clear_cache!(box)
            @test position() ≈ pos
            @test IR._cached_value(IR._cache(box).params, 98).z == 1
        end

        @testset "Rows that are read together" begin
            rows = [1, 4, 4, 8, 9, 10, 11]
            spans(; kwargs...) = begin
                inds, i = UnitRange{Int}[], 1
                while i <= length(rows)
                    push!(inds, i:IR._last_in_span(rows, i; kwargs...))
                    i = last(last(inds)) + 1
                end
                inds
            end
            @test spans() == [1:7]
            @test spans(; maxgap=2) == [1:3, 4:7]
            @test spans(; maxgap=3, maxspan=8) == [1:4, 5:7]
            @test spans(; maxspan=1) == [1:1, 2:3, 4:4, 5:5, 6:6, 7:7]
        end

        @testset "Files with the same number" begin
            dir = write_mockdata(realtempdir())
            lhalotree = joinpath(dir, "postprocessing", "trees", "LHaloTree")
            cp(joinpath(lhalotree, "trees_sf1_099.0.hdf5"), joinpath(lhalotree, "trees_sf1_050.0.hdf5"))
            box = IllustrisSimulation(dir; name="Box")
            @test_throws "several files of the LHaloTree merger tree with the number 0" get_tree(
                box;
                type=:lhalotree,
            )
        end

        @testset "Random trees with small blocks" begin
            dir = write_mockdata(realtempdir())
            rng = Xoshiro(1)
            # the descendants of nodes are nodes of a later snapshot, which come before them
            function random_tree(n)
                nodes = [(; snap=99, id=0, desc=0, halo=0)]
                for k in 2:n
                    desc = rand(rng, 0:(k - 1))
                    desc != 0 && nodes[desc].snap == 60 && (desc = 0)
                    snap = desc == 0 ? 99 : rand(rng, max(60, nodes[desc].snap - 2):(nodes[desc].snap - 1))
                    push!(nodes, (; snap, id=10 + k, desc, halo=rand(rng, 0:3)))
                end
                return nodes
            end
            files = [[random_tree(rand(rng, 1:200)) for _ in 1:3] for _ in 1:3]
            write_mocktrees(dir, files)
            box = IllustrisSimulation(dir; name="Box")
            key(n) =
                isnothing(n) ? nothing : (get_snapshotid(n), CRB.get_tree_subhalo_identifiers(n).subhaloid)
            for format in (IR._SUBLINK, IR._LHALOTREE)
                tree = IR._open_tree(box, format; nrows=7, maxblocks=3)
                for (i, trees) in pairs(files)
                    start = 0
                    for (t, mocktree) in pairs(trees)
                        links = mock_links(mocktree)
                        order, _ = _depth_first(mocktree, links)
                        # the row of each node
                        rows = format === IR._SUBLINK ? start .+ invperm(order) : eachindex(mocktree)
                        group = format === IR._SUBLINK ? 0 : t - 1
                        nodes = [IR.IllustrisMergerTreeNode(tree, i - 1, group, row) for row in rows]
                        for f in (
                            first_progenitor,
                            descendant,
                            next_progenitor_sibling,
                            first_halo_in_fof,
                            next_halo_in_fof,
                        )
                            @test all(
                                k -> f(nodes[k]) == get(nodes, links[nameof(f)][k], nothing),
                                eachindex(nodes),
                            )
                        end
                        @test key.(nodes) == [(n.snap, n.id) for n in mocktree]
                        @test length(tree.blocks.blocks) <= 3
                        # the last descendant and its progenitors are the ones of the default method
                        k = rand(rng, eachindex(nodes))
                        treenodes = nodes_in_tree(nodes[k])
                        @test treenodes ==
                              invoke(nodes_in_tree, Tuple{CRB.AbstractSimulationMergerTreeNode}, nodes[k])
                        # the relations as columns are the stored links
                        if format === IR._SUBLINK
                            range = first(treenodes).row .+ (0:(length(treenodes) - 1))
                            relations = (:next_progenitor_sibling, :first_progenitor, :descendant)
                            columns = IR._open_group(tree, i - 1, 0) do g
                                IR._read_relations(g, format, relations, range)
                            end
                            index(n) = isnothing(n) ? 0 : n.row - first(range) + 1
                            stored(f) = index.(f.(treenodes))
                            @test columns == (
                                stored(next_progenitor_sibling),
                                stored(first_progenitor),
                                stored(descendant),
                            )
                        end
                        # the values of several nodes in any order
                        inds = rand(rng, eachindex(nodes), 20)
                        @test CRB.read_prop_simunits(nodes[inds], :pos) ==
                              MOCK_SUBHALOS["SubhaloPos"][:, [mod1(mocktree[i].id + 1, 5) for i in inds]]
                        start += length(mocktree)
                    end
                end
            end
        end

        @testset "CosmoReaderBase interface" begin
            CRB.test_interface(
                sim;
                snapshotid=98,
                typeprops=[:gas => [:mass]],
                haloid=0,
                subhaloid=2,
                nodeprops=[:vmax, :pos, :GroupPos, :SubhaloMassType],
            )
        end

        @testset "SubLink_gal" begin
            @test sprint(show, get_tree(sim; type=:sublink_gal)) == "SubLink_gal merger tree of Box"
            subhalo = Subhalo(s99, 0)
            tree, galtree = (read_tree(subhalo, [:vmax]; type) for type in (:sublink, :sublink_gal))
            @test galtree.vmax == tree.vmax && galtree.descendant == tree.descendant
            # a subhalo without stars, which is only in the other trees
            dir = write_mockdata(realtempdir())
            offsets = joinpath(dir, "postprocessing", "offsets", "offsets_099.hdf5")
            h5open(f -> f["Subhalo/SubLink_gal/RowNum"][3] = -1, offsets, "r+")
            subhalo = Subhalo(get_snapshot(IllustrisSimulation(dir; name="Box"), 99), 2)
            @test isnothing(first_progenitor(subhalo))
            @test has_tree_node(subhalo) === true
            @test has_tree_node(subhalo; type=:lhalotree)
            @test has_tree_node(subhalo; type=:sublink_gal) === false
            @test !has_tree_node(get_tree(get_simulation(get_snapshot(subhalo)); type=:sublink_gal), subhalo)
            @test has_tree_node(Halo(get_snapshot(subhalo), 0); type=:sublink_gal)
            @test_throws "the subhalo ID 5 is outside of the IDs 0:4" has_tree_node(
                Subhalo(get_snapshot(subhalo), 5),
            )
            @test_throws "the subhalo 2 of Snapshot 99 of Box is not in the SubLink_gal" first_progenitor(
                subhalo;
                type=:sublink_gal,
            )
        end

        @testset "Missing or inconsistent files" begin
            dir = write_mockdata(realtempdir())
            trees = joinpath(dir, "postprocessing", "trees")
            box = IllustrisSimulation(dir; name="Box")
            subhalo = Subhalo(get_snapshot(box, 99), 0)
            @test_throws "has to be :sublink, :sublink_gal, or :lhalotree, but is :other" get_tree(
                box;
                type=:other,
            )
            offsets = joinpath(dir, "postprocessing", "offsets", "offsets_099.hdf5")
            h5open(f -> f["Subhalo/SubLink/RowNum"][1] = 1, offsets, "r+")
            @test_throws "the offsets of the subhalo 0 of Snapshot 99 of Box are those of the" get_tree_node(
                subhalo,
            )
            h5open(f -> f["Subhalo/SubLink/RowNum"][1] = 100, offsets, "r+")
            IR.clear_cache!(box)
            @test_throws "the row 95 is after the last row of the SubLink merger tree" get_tree_node(subhalo)
            smallblocks = IR._open_tree(box, IR._SUBLINK; nrows=2)
            @test_throws "the row 95 is after the last row of the SubLink merger tree" get_tree_node(
                smallblocks,
                subhalo,
            )
            h5open(f -> f["Subhalo/LHaloTree/File"][1] = 7, offsets, "r+")
            @test_throws "has no file with the number 7" get_tree_node(subhalo; type=:lhalotree)
            rm(joinpath(trees, "SubLink", "tree_extended.1.hdf5"))
            IR.clear_cache!(box)
            @test_throws "are for 2 files, but it has the files with the numbers [0]" get_tree_node(subhalo)
            h5open(f -> f["FileOffsets/SubLink"][:] = [6, 0], offsets, "r+")
            touch(joinpath(trees, "SubLink", "tree_extended.1.hdf5"))
            IR.clear_cache!(box)
            @test_throws "are not sorted from 0" get_tree_node(subhalo)
            h5open(
                f -> f["FirstProgenitorID"][1] = 10,
                joinpath(trees, "SubLink", "tree_extended.0.hdf5"),
                "r+",
            )
            node = IR.IllustrisMergerTreeNode(get_tree(box), 0, 0, 1)
            @test_throws "FirstProgenitorID of the SubLink merger tree links to nodes outside" descendant(
                node,
            )
            h5open(f -> delete_object(f, "Subhalo/SubLink"), offsets, "r+")
            IR.clear_cache!(box)
            @test_throws "does not have the dataset Subhalo/SubLink/RowNum" get_tree_node(subhalo)
            rm(offsets)
            IR.clear_cache!(box)
            @test_throws "require the file" get_tree_node(subhalo)
            @test_throws "require the file" has_tree_node(subhalo)
            rm(joinpath(trees, "SubLink"); recursive=true)
            IR.clear_cache!(box)
            @test !has_tree(box) && has_tree(box; type=:lhalotree)
            @test_throws "has no files of the SubLink merger tree" get_tree(box)

            # links that are inconsistent with the order of the rows
            dir = write_mockdata(realtempdir())
            file = joinpath(dir, "postprocessing", "trees", "SubLink", "tree_extended.0.hdf5")
            h5open(f -> f["DescendantID"][2] = f["SubhaloID"][5], file, "r+")
            box = IllustrisSimulation(dir; name="Box")
            @test_throws "is not a node before it in its tree" read_tree(
                Subhalo(get_snapshot(box, 99), 0),
                [:vmax],
            )
            h5open(f -> f["FirstSubhaloInFOFGroupID"][1] = -1, file, "r+")
            IR.clear_cache!(box)
            @test_throws "has no first subhalo in its halo" first_halo_in_fof(
                get_tree_node(Subhalo(get_snapshot(box, 99), 0)),
            )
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
        # the same directory with a trailing slash, as a symbolic link, and as a relative path
        for dir in (joinpath(MOCKDIR, ""), joinpath(tngdir, "TNG50-1"))
            @test TNG50(2; dir) === TNG50(2; dir=MOCKDIR)
        end
        # no relative path leads to another drive on Windows, so it starts next to the directory
        cd(dirname(MOCKDIR)) do
            @test TNG50(2; dir=basename(MOCKDIR)) === TNG50(2; dir=MOCKDIR)
        end

        for name in ("Illustris-1", "Illustris-3-Dark", "TNG-Cluster")
            symlink(MOCKDIR, joinpath(tngdir, name))
        end
        withenv("ILLUSTRIS_DIR" => tngdir, "TNG_DIR" => tngdir) do
            @test IR.get_illustris_dir() == tngdir
            @test CRB.get_name(Illustris()) == "Illustris-1"
            @test CRB.get_name(Illustris(3, :dm)) == "Illustris-3-Dark"
            @test haskey(CRB.get_config(Illustris()).particle_config, :Volume)
            @test CRB.get_name(TNGCluster()) == "TNG-Cluster"
            @test TNGCluster() === TNGCluster(; dir=MOCKDIR)
            @test :bound1 in particle_types(TNGCluster())
        end
        @test_throws "resolution level of Illustris has to be between 1 and 3" Illustris(4)
        withenv("ILLUSTRIS_DIR" => "/path/to/nowhere") do
            @test_throws "ILLUSTRIS_DIR is \"/path/to/nowhere\"" Illustris()
        end
        @test_throws "resolution level of TNG100 has to be between 1 and 3" TNG100(4)
        @test_throws "has to be :bao or :dm" TNG50(1, :gas)
        withenv("TNG_DIR" => "/path/to/nowhere") do
            @test_throws "TNG_DIR is \"/path/to/nowhere\"" TNG50()
        end
        home = realtempdir()
        # the home directory is USERPROFILE on Windows
        withenv("TNG_DIR" => nothing, "HOME" => home, "USERPROFILE" => home) do
            @test_throws "set the environment variable TNG_DIR" TNG50()
            mkdir(joinpath(home, "sims.TNG"))
            @test IR.get_tng_dir() == joinpath(home, "sims.TNG")
        end
    end
end
