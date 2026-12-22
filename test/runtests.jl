using IllustrisReader
using Test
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
