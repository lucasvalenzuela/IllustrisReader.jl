# The conversions from the simulation units of the Illustris and IllustrisTNG simulations to comoving units, as the factor and the unit.
# The factors take the parameters `p` of a snapshot, with the little h `p.h0` and the redshift `p.z`. CosmoReaderBase
# multiplies the values by the factor for comoving units, and further by the scale factor a = 1 / (1 + z) to the power
# of the distance exponent of the property for physical units.
#
# The internal units are 1e10 Msun/h for masses, comoving kpc/h for lengths, and km/s for velocities. The unit of time
# is (kpc/h) / (km/s), which the data specification rounds to 0.978 Gyr/h.
const _GYR = 0.9777922216807892 # 1 kpc / (km/s) in Gyr
const _MASS = (p -> 1e10 / p.h0, u"Msun")
# (1e10 Msun/h) / (_GYR Gyr/h), in the unit of the star formation rates
const _MDOT = (p -> 10 / _GYR, u"Msun/yr")
const _POS = (p -> 1 / p.h0, u"kpc")
# The velocities in the snapshots are the physical peculiar velocities divided by sqrt(a). The comoving velocity of
# CosmoReaderBase is the physical one divided by a, with the distance exponent 1.
const _VEL = (p -> sqrt(1 + p.z), u"km/s")
# Velocities that the files have in physical units, with the distance exponent 1.
const _PHYSVEL = (p -> 1 + p.z, u"km/s")
const _SPIN = (p -> 1 / p.h0, u"kpc*km/s")
const _ENERGY = (nothing, u"(km/s)^2") # per unit mass
const _DENSITY = (p -> 1e10 * p.h0^2, u"Msun/kpc^3")
# with the distance exponent -3, or -4 for the magnetic pressure
const _PRESSURE = (p -> 1e10 * p.h0^2, u"Msun*(km/s)^2/kpc^3")
const _SFR = (nothing, u"Msun/yr")
# The energies injected by black holes, with the distance exponent 2.
const _BHENERGY = (p -> 1e10 / p.h0, u"Msun*(km/s)^2")
# The physical magnetic field is h / a^2 times the square root of the unit of pressure, 1e10 Msun (km/s)^2 / kpc^3,
# which is 2.6015e-6 Gauss. The comoving field is a^2 times the physical one, with the distance exponent -2.
const _GAUSS = 2.6015198102738577e-6
const _BFIELD = (p -> _GAUSS * p.h0, u"Gauss")
const _NONE = (nothing, nothing)

# The kinds of simulations, whose files differ in some fields and particle types.
const _KINDS = (:tng, :illustris, :zoom)

_check_kind(kind) =
    kind in _KINDS ||
    throw(ArgumentError("the kind of simulation has to be :tng, :illustris, or :zoom, but is $(repr(kind))"))

# The names of the elements in the metal fractions. Illustris does not have the last value, all other elements.
_elements(kind) =
    kind === :illustris ? (:H, :He, :C, :N, :O, :Ne, :Mg, :Si, :Fe) :
    (:H, :He, :C, :N, :O, :Ne, :Mg, :Si, :Fe, :Ej)
const _BANDS = (:u, :b, :V, :K, :g, :r, :i, :z)
# the names of the particle types 0 to 5 in the properties by type of the halos and subhalos
_type_names(kind) = (:gas, :dm, kind === :zoom ? :bound1 : :none, :tracers, :stars, :bh)

"""
    IllustrisReader.default_particle_types(kind::Symbol=:tng)

Returns the particle types of the simulations: `:gas` (type 0), `:dm` (1), `:tracers` (3), `:stars` (4), and `:bh` (5).
For the kind of simulation `kind=:zoom`, they include the low-resolution dark matter `:bound1` (2).

The files also hold the wind particles, gas in the wind phase, as type 4. They have a `GFM_StellarFormationTime` of at
most 0 and are read as the additional particle type `:wind`, so `:stars` does not include them.

# Examples
```jldoctest
julia> IllustrisReader.default_particle_types()[:stars]
"PartType4"
```
"""
function default_particle_types(kind::Symbol=:tng)
    _check_kind(kind)
    c = ParticleTypeConfig{String}()
    add_particle_type!(c, "PartType0", :gas, 1)
    add_particle_type!(c, "PartType1", :dm, 2)
    kind === :zoom && add_particle_type!(c, "PartType2", :bound1, 3)
    add_particle_type!(c, "PartType3", :tracers, 4)
    add_particle_type!(c, "PartType4", :stars, 5)
    add_particle_type!(c, "PartType5", :bh, 6)
    return c
end

"""
    IllustrisReader.default_particle_config(kind::Symbol=:tng)

Returns the default config of the particle properties for the kind of simulation, `:tng`, `:illustris`, or `:zoom`, with
their names in the files, units, and identifiers. A simulation or snapshot can have only some of the properties.

# Examples
```jldoctest
julia> IllustrisReader.default_particle_config()[:pos]
"Coordinates"
```
"""
function default_particle_config(kind::Symbol=:tng)
    _check_kind(kind)
    c = PropertyConfig{String}()
    add_property!(c, "Coordinates", _POS, 1, :pos, :Coordinates, :POS)
    add_property!(c, "Density", _DENSITY, -3, :rho, :Density, :RHO)
    add_property!(c, "InternalEnergy", _ENERGY, :u, :InternalEnergy, :U)
    add_property!(c, "InternalEnergyOld", _ENERGY, :uold, :InternalEnergyOld, :UOLD)
    add_property!(c, "Masses", _MASS, :mass, :Masses, :MASS)
    add_property!(c, "ParticleIDs", _NONE, :id, :ParticleIDs, :ID)
    add_property!(c, "Pressure", _PRESSURE, -3, :Pressure, :pressure)
    # the units of the time steps are not documented
    add_property!(c, "TimeStep", _NONE, :TimeStep, :timestep)
    add_property!(c, "TimebinHydro", _NONE, :TimebinHydro, :timebin_hydro)
    add_property!(c, "Potential", (p -> 1 + p.z, u"(km/s)^2"), :pot, :Potential, :POT)
    add_property!(c, "StarFormationRate", _SFR, :sfr, :StarFormationRate, :SFR)
    add_property!(c, "Velocities", _VEL, 1, :vel, :Velocities, :VEL)
    add_property!(c, "GFM_InitialMass", _MASS, :im, :GFM_InitialMass, :InitialMass, :iM)
    add_property!(c, "GFM_Metallicity", _NONE, :met, :GFM_Metallicity, :Metallicity)
    add_property!(
        c,
        "GFM_StellarFormationTime",
        _NONE,
        :a_form,
        :GFM_StellarFormationTime,
        :StellarFormationTime,
        :BH_FormationTime,
        :FormationTime,
        :AGE,
    )
    add_property!(c, "BH_Mass", _MASS, :bhma, :BH_Mass, :BHMA)
    add_property!(c, "BH_Mdot", _MDOT, :bhmd, :BH_Mdot, :BHMD)
    add_property!(c, "BH_Progs", _NONE, :bhpc, :BH_Progs, :BHPC)
    add_property!(c, "StellarHsml", _POS, 1, :hsml, :StellarHsml, :HSML)
    add_property!(c, "GFM_Metals", _NONE, _elements(kind), :GFM_Metals, :zsfrac, :Metals, :ZsFrac)
    add_property!(c, "CenterOfMass", _POS, 1, :CenterOfMass, :com, :center_of_mass)
    add_property!(c, "ElectronAbundance", _NONE, :ElectronAbundance, :electron_abundance, :nefrac)
    add_property!(
        c,
        "EnergyDissipation",
        (p -> (1 + p.z) * 1e10, u"Msun/kpc*(km/s)^3"),
        :EnergyDissipation,
        :energy_dissipation,
        :ediss,
    )
    # 4π times the flux
    add_property!(
        c,
        "GFM_AGNRadiation",
        (p -> 1 / 4π, u"erg/s/cm^2"),
        :GFM_AGNRadiation,
        :agn_radiation,
        :agnrad,
    )
    add_property!(c, "GFM_CoolingRate", (nothing, u"erg*cm^3/s"), :GFM_CoolingRate, :coolingrate, :coolrate)
    add_property!(
        c,
        "GFM_MetalsTagged",
        _NONE,
        (:SNIa, :SNII, :AGB, :NSNS, :FeSNIa, :FeSNII),
        :GFM_MetalsTagged,
        :metals_tagged,
        :mettag,
    )
    add_property!(
        c,
        "GFM_WindDMVelDisp",
        _PHYSVEL,
        1,
        :GFM_WindDMVelDisp,
        :wind_dm_velocity_dispersion,
        :wind_dm_veldisp,
    )
    add_property!(
        c,
        "GFM_WindHostHaloMass",
        _MASS,
        :GFM_WindHostHaloMass,
        :wind_host_halo_mass,
        :mtot_host_wind,
    )
    add_property!(c, "Machnumber", _NONE, :Machnumber, :machnumber, :mach)
    add_property!(c, "MagneticField", _BFIELD, -2, :MagneticField, :magnetic_field, :bfield)
    # In Heaviside-Lorentz units, unlike MagneticField. It scales as h^2 / a^3, a magnetic field divided by a length. The
    # data specification gives h^3 instead.
    add_property!(
        c,
        "MagneticFieldDivergence",
        (p -> sqrt(4π) * _GAUSS * p.h0^2, u"Gauss/kpc"),
        -3,
        :MagneticFieldDivergence,
        :magnetic_field_divergence,
        :bfield_div,
    )
    add_property!(
        c,
        "NeutralHydrogenAbundance",
        _NONE,
        :NeutralHydrogenAbundance,
        :neutral_hydrogen_abundance,
        :nhfrac,
    )
    add_property!(c, "SubfindDMDensity", _DENSITY, -3, :SubfindDMDensity, :local_dm_density, :rhodm_local)
    add_property!(c, "SubfindDensity", _DENSITY, -3, :SubfindDensity, :local_density, :rho_local)
    add_property!(c, "SubfindHsml", _POS, 1, :SubfindHsml, :hsml_dm)
    add_property!(c, "SubfindVelDisp", _PHYSVEL, 1, :SubfindVelDisp, :veldisp_dm)
    add_property!(c, "FluidQuantities", _NONE, :FluidQuantities, :fluid_quantities)
    add_property!(c, "TracerID", _NONE, :TracerID, :tracer_id)
    add_property!(c, "ParentID", _NONE, :ParentID, :parent_id)
    add_property!(c, "BirthPos", _POS, 1, :BirthPos, :pos_birth)
    # The peculiar velocity at the formation times the scale factor at that time, which differs between the stars, so no
    # factor for the snapshot applies. This differs from the data specification, which gives km/s sqrt(a).
    add_property!(c, "BirthVel", (nothing, u"km/s"), :BirthVel, :vel_birth)
    add_property!(
        c,
        "GFM_StellarPhotometrics",
        _NONE,
        _BANDS,
        :GFM_StellarPhotometrics,
        :StellarPhotometrics,
        :stellar_photometrics,
        :mag,
    )
    # The magnetic pressure B^2 / 8π, which scales as h^2 / a^4 like the square of MagneticField: in the files of TNG50, it
    # is MagneticField^2 / 8π of the gas around the black holes at all redshifts. This differs from the data
    # specification, which gives h^4 / a^4 1e10 Msun (km/s)^2 / ckpc^3.
    add_property!(c, "BH_BPressure", _PRESSURE, -4, :BH_BPressure, :bh_bpressure, :bpressure)
    add_property!(
        c,
        "BH_CumEgyInjection_QM",
        _BHENERGY,
        2,
        :BH_CumEgyInjection_QM,
        :cum_energy_injection_quasar,
        :CumEgyInjection_QM,
        :e_inj_quasar,
    )
    add_property!(
        c,
        "BH_CumEgyInjection_RM",
        _BHENERGY,
        2,
        :BH_CumEgyInjection_RM,
        :cum_energy_injection_wind,
        :CumEgyInjection_RM,
        :e_inj_wind,
    )
    add_property!(
        c,
        "BH_CumMassGrowth_QM",
        _MASS,
        :BH_CumMassGrowth_QM,
        :cum_mass_growth_quasar,
        :CumMassGrowth_QM,
        :m_acc_quasar,
    )
    add_property!(
        c,
        "BH_CumMassGrowth_RM",
        _MASS,
        :BH_CumMassGrowth_RM,
        :cum_mass_growth_wind,
        :CumMassGrowth_RM,
        :m_acc_wind,
    )
    add_property!(c, "BH_Density", _DENSITY, -3, :BH_Density, :rho_gas)
    add_property!(
        c,
        kind === :illustris ? "HostHaloMass" : "BH_HostHaloMass",
        _MASS,
        :BH_HostHaloMass,
        :HostHaloMass,
        :mtot_halo_bh,
    )
    add_property!(c, "BH_Hsml", _POS, 1, :BH_Hsml, :bh_hsml, :hsml_bh)
    add_property!(c, "BH_MdotBondi", _MDOT, :BH_MdotBondi, :MdotBondi, :bh_mdot_bondi, :mdot_bondi)
    add_property!(
        c,
        "BH_MdotEddington",
        _MDOT,
        :BH_MdotEddington,
        :MdotEddington,
        :bh_mdot_eddington,
        :mdot_eddington,
    )
    add_property!(c, "BH_Pressure", _PRESSURE, -3, :BH_Pressure, :bh_pressure)
    add_property!(c, "BH_U", _ENERGY, :BH_U, :bh_u)
    add_property!(c, "AllowRefinement", _NONE, :AllowRefinement, :allow_refinement, :Refined, :refined)
    add_property!(c, "BH_WindCount", _NONE, :BH_WindCount, :WindCount, :bh_windcount, :windcount)
    add_property!(c, "BH_WindTimes", _NONE, :BH_WindTimes, :WindTimes, :bh_windtimes, :windtimes)
    add_property!(
        c,
        "BH_MPB_CumEgyLow",
        _BHENERGY,
        2,
        :BH_MPB_CumEgyLow,
        :MPB_CumEgyLow,
        :bh_mpb_cum_energy_low,
        :mpb_cum_energy_low,
    )
    add_property!(
        c,
        "BH_MPB_CumEgyHigh",
        _BHENERGY,
        2,
        :BH_MPB_CumEgyHigh,
        :MPB_CumEgyHigh,
        :bh_mpb_cum_energy_high,
        :mpb_cum_energy_high,
    )
    if kind === :illustris
        add_property!(c, "NumTracers", _NONE, :NumTracers, :num_tracers)
        add_property!(c, "SmoothingLength", _POS, 1, :SmoothingLength, :smoothing_length)
        add_property!(c, "Volume", (p -> 1 / p.h0^3, u"kpc^3"), 3, :Volume, :volume)
        add_property!(c, "BH_Mass_bubbles", _MASS, :BH_Mass_bubbles, :bh_mass_bubbles)
        add_property!(c, "BH_Mass_ini", _MASS, :BH_Mass_ini, :bh_mass_ini)
    end
    return c
end

"""
    IllustrisReader.default_halo_config(kind::Symbol=:tng)

Returns the default config of the halo properties for the kind of simulation, `:tng`, `:illustris`, or `:zoom`, with
their names in the files, units, and identifiers. A simulation or snapshot can have only some of the properties.

# Examples
```jldoctest
julia> IllustrisReader.default_halo_config()[:m200_crit]
"Group_M_Crit200"
```
"""
function default_halo_config(kind::Symbol=:tng)
    _check_kind(kind)
    c = PropertyConfig{String}()
    add_property!(c, "GroupFirstSub", _NONE, :fsub, :GroupFirstSub, :FirstSub, :FSUB)
    add_property!(c, "GroupLen", _NONE, :glen, :GroupLen, :GroupLength, :GLEN)
    add_property!(c, "GroupMass", _MASS, :mtot, :GroupMass, :MTOT)
    add_property!(c, "GroupNsubs", _NONE, :nsub, :GroupNsubs, :Nsubs, :NSUB)
    add_property!(c, "GroupPos", _POS, 1, :pos, :GroupPos, :GroupPosition, :Position, :GPOS)
    add_property!(c, "GroupSFR", _SFR, :sfr, :GroupSFR, :GSFR, :SFR)
    add_property!(
        c,
        "GroupVel",
        (p -> (1 + p.z)^2, u"km/s"),
        1,
        :vel,
        :GroupVel,
        :GroupVelocity,
        :Velocity,
        :GVEL,
    )
    add_property!(c, "Group_M_Crit200", _MASS, :mcri, :m200_crit, :Group_M_Crit200, :M_Crit200, :MCRI)
    add_property!(c, "Group_M_Crit500", _MASS, :m5cc, :m500_crit, :Group_M_Crit500, :M_Crit500, :M5CC)
    add_property!(
        c,
        "Group_M_Mean200",
        _MASS,
        :mmea,
        :m200_mean,
        :Group_M_Mean200,
        :M_Mean200,
        :Group_M_Mean,
        :M_Mean,
        :MMEA,
        :M200,
    )
    add_property!(
        c,
        "Group_M_TopHat200",
        _MASS,
        :mtop,
        :mvir,
        :Group_M_TopHat200,
        :M_TopHat200,
        :Group_M_Virial,
        :M_Virial,
        :MTOP,
        :MVIR,
    )
    add_property!(c, "Group_R_Crit200", _POS, 1, :rcri, :r200_crit, :Group_R_Crit200, :R_Crit200, :RCRI)
    add_property!(c, "Group_R_Crit500", _POS, 1, :r5cc, :r500_crit, :Group_R_Crit500, :R_Crit500, :R5CC)
    add_property!(
        c,
        "Group_R_Mean200",
        _POS,
        1,
        :rmea,
        :r200_mean,
        :Group_R_Mean200,
        :R_Mean200,
        :Group_R_Mean,
        :R_Mean,
        :RMEA,
        :R200,
    )
    add_property!(
        c,
        "Group_R_TopHat200",
        _POS,
        1,
        :rtop,
        :rvir,
        :Group_R_TopHat200,
        :R_TopHat200,
        :Group_R_Virial,
        :R_Virial,
        :RTOP,
        :RVIR,
    )
    add_property!(c, "GroupBHMass", _MASS, :GroupBHMass, :BHMass, :bh_mass)
    add_property!(c, "GroupBHMdot", _MDOT, :GroupBHMdot, :BHMdot, :bh_mdot)
    add_property!(c, "GroupCM", _POS, 1, :GroupCM, :CM, :com)
    add_property!(
        c,
        "GroupGasMetalFractions",
        _NONE,
        _elements(kind),
        :GroupGasMetalFractions,
        :GasMetalFractions,
        :gas_metal_fractions,
        :gas_zfrac,
    )
    add_property!(
        c,
        "GroupGasMetallicity",
        _NONE,
        :GroupGasMetallicity,
        :GasMetallicity,
        :gas_metallicity,
        :gas_met,
    )
    add_property!(c, "GroupLenType", _NONE, _type_names(kind), :GroupLenType, :LenType, :glen_type)
    add_property!(c, "GroupMassType", _MASS, _type_names(kind), :GroupMassType, :MassType, :mtot_type)
    add_property!(
        c,
        "GroupStarMetalFractions",
        _NONE,
        _elements(kind),
        :GroupStarMetalFractions,
        :StarMetalFractions,
        :star_metal_fractions,
        :star_zfrac,
    )
    add_property!(
        c,
        "GroupStarMetallicity",
        _NONE,
        :GroupStarMetallicity,
        :StarMetallicity,
        :star_metallicity,
        :star_met,
    )
    add_property!(c, "GroupWindMass", _MASS, :GroupWindMass, :WindMass, :wind_mass, :mwind)
    add_property!(
        c,
        "GroupContaminationFracByMass",
        _NONE,
        :GroupContaminationFracByMass,
        :ContaminationFracByMass,
        :contamination_fraction_by_mass,
        :cont_frac_mass,
    )
    add_property!(
        c,
        "GroupContaminationFracByNumPart",
        _NONE,
        :GroupContaminationFracByNumPart,
        :ContaminationFracByNumPart,
        :contamination_fraction_by_num_part,
        :cont_frac_num,
    )
    add_property!(
        c,
        "GroupOrigHaloID",
        _NONE,
        :GroupOrigHaloID,
        :OrigHaloID,
        :orig_halo_id,
        :orig_id,
        :original_halo_id,
    )
    add_property!(
        c,
        "GroupPrimaryZoomTarget",
        _NONE,
        :GroupPrimaryZoomTarget,
        :PrimaryZoomTarget,
        :primary_zoom_target,
        :zoom_target,
    )
    add_property!(c, "GroupOffsetType", _NONE, :GroupOffsetType, :OffsetType, :offset_type)
    add_property!(
        c,
        "TracerLengthType",
        _NONE,
        :TracerLengthType,
        :GroupTracerLengthType,
        :tracer_length_type,
    )
    add_property!(
        c,
        "TracerOffsetType",
        _NONE,
        :TracerOffsetType,
        :GroupTracerOffsetType,
        :tracer_offset_type,
    )
    return c
end

"""
    IllustrisReader.default_subhalo_config(kind::Symbol=:tng)

Returns the default config of the subhalo properties for the kind of simulation, `:tng`, `:illustris`, or `:zoom`, with
their names in the files, units, and identifiers. A simulation or snapshot can have only some of the properties.

# Examples
```jldoctest
julia> IllustrisReader.default_subhalo_config()[:vmax]
"SubhaloVmax"
```
"""
function default_subhalo_config(kind::Symbol=:tng)
    _check_kind(kind)
    c = PropertyConfig{String}()
    add_property!(
        c,
        "SubhaloGrNr",
        _NONE,
        :grnr,
        :SubhaloGrNr,
        :GrNr,
        :SubhaloGroupNumber,
        :GroupNumber,
        :GRNR,
    )
    add_property!(c, "SubhaloIDMostbound", _NONE, :mbid, :SubhaloIDMostbound, :IDMostbound, :MBID)
    add_property!(c, "SubhaloLen", _NONE, :slen, :SubhaloLen, :SubhaloLength, :SLEN)
    add_property!(c, "SubhaloMass", _MASS, :msub, :SubhaloMass, :Mass, :MSUB)
    add_property!(c, "SubhaloMassType", _MASS, _type_names(kind), :smst, :SubhaloMassType, :MassType, :SMST)
    add_property!(c, "SubhaloParent", _NONE, :ssub, :SubhaloParent, :SSUB)
    add_property!(c, "SubhaloPos", _POS, 1, :pos, :SubhaloPos, :SubhaloPosition, :Position, :SPOS)
    add_property!(c, "SubhaloSFR", _SFR, :sfr, :SubhaloSFR, :SSFR, :SFR)
    add_property!(c, "SubhaloSpin", _SPIN, :spin, :SubhaloSpin, :SPIN)
    add_property!(c, "SubhaloVel", _PHYSVEL, 1, :vel, :SubhaloVel, :SubhaloVelocity, :Velocity, :SVEL)
    add_property!(c, "SubhaloVmax", _PHYSVEL, 1, :vmax, :SubhaloVmax, :Vmax, :VMAX)
    add_property!(c, "SubhaloVmaxRad", _POS, 1, :rmax, :SubhaloVmaxRad, :VmaxRad, :RMAX)
    add_property!(c, "SubhaloFlag", _NONE, :SubhaloFlag, :Flag, :flag)
    add_property!(c, "SubhaloBHMass", _MASS, :SubhaloBHMass, :BHMass, :bh_mass)
    add_property!(c, "SubhaloBHMdot", _MDOT, :SubhaloBHMdot, :BHMdot, :bh_mdot)
    add_property!(c, "SubhaloBfldDisk", _BFIELD, -2, :SubhaloBfldDisk, :BfldDisk, :bfield_disk)
    add_property!(c, "SubhaloBfldHalo", _BFIELD, -2, :SubhaloBfldHalo, :BfldHalo, :bfield_halo)
    add_property!(c, "SubhaloCM", _POS, 1, :SubhaloCM, :CM, :com)
    add_property!(
        c,
        "SubhaloGasMetalFractions",
        _NONE,
        _elements(kind),
        :SubhaloGasMetalFractions,
        :GasMetalFractions,
        :gas_metal_fractions,
        :gas_zfrac,
    )
    add_property!(
        c,
        "SubhaloGasMetalFractionsHalfRad",
        _NONE,
        _elements(kind),
        :SubhaloGasMetalFractionsHalfRad,
        :GasMetalFractionsHalfRad,
        :gas_metal_fractions_rhalf,
        :gas_zfrac_rhalf,
    )
    add_property!(
        c,
        "SubhaloGasMetalFractionsMaxRad",
        _NONE,
        _elements(kind),
        :SubhaloGasMetalFractionsMaxRad,
        :GasMetalFractionsMaxRad,
        :gas_metal_fractions_rmax,
        :gas_zfrac_rmax,
    )
    add_property!(
        c,
        "SubhaloGasMetalFractionsSfr",
        _NONE,
        _elements(kind),
        :SubhaloGasMetalFractionsSfr,
        :GasMetalFractionsSfr,
        :gas_metal_fractions_sfr,
        :gas_zfrac_sf,
    )
    add_property!(
        c,
        "SubhaloGasMetalFractionsSfrWeighted",
        _NONE,
        _elements(kind),
        :SubhaloGasMetalFractionsSfrWeighted,
        :GasMetalFractionsSfrWeighted,
        :gas_metal_fractions_sfr_weighted,
        :gas_zfrac_sfweight,
    )
    add_property!(
        c,
        "SubhaloGasMetallicity",
        _NONE,
        :SubhaloGasMetallicity,
        :GasMetallicity,
        :gas_metallicity,
        :gas_met,
    )
    add_property!(
        c,
        "SubhaloGasMetallicityHalfRad",
        _NONE,
        :SubhaloGasMetallicityHalfRad,
        :GasMetallicityHalfRad,
        :gas_metallicity_rhalf,
        :gas_met_rhalf,
    )
    add_property!(
        c,
        "SubhaloGasMetallicityMaxRad",
        _NONE,
        :SubhaloGasMetallicityMaxRad,
        :GasMetallicityMaxRad,
        :gas_metallicity_rmax,
        :gas_met_rmax,
    )
    add_property!(
        c,
        "SubhaloGasMetallicitySfr",
        _NONE,
        :SubhaloGasMetallicitySfr,
        :GasMetallicitySfr,
        :gas_metallicity_sfr,
        :gas_met_sf,
    )
    add_property!(
        c,
        "SubhaloGasMetallicitySfrWeighted",
        _NONE,
        :SubhaloGasMetallicitySfrWeighted,
        :GasMetallicitySfrWeighted,
        :gas_metallicity_sfr_weighted,
        :gas_met_sfweight,
    )
    add_property!(c, "SubhaloHalfmassRad", _POS, 1, :SubhaloHalfmassRad, :HalfmassRad, :halfmass_rad, :rhalf)
    add_property!(
        c,
        "SubhaloHalfmassRadType",
        _POS,
        1,
        _type_names(kind),
        :SubhaloHalfmassRadType,
        :HalfmassRadType,
        :halfmass_rad_type,
        :rhalf_type,
    )
    add_property!(c, "SubhaloLenType", _NONE, _type_names(kind), :SubhaloLenType, :LenType, :slen_type)
    add_property!(c, "SubhaloMassInHalfRad", _MASS, :SubhaloMassInHalfRad, :MassInHalfRad, :msub_rhalf)
    add_property!(
        c,
        "SubhaloMassInHalfRadType",
        _MASS,
        _type_names(kind),
        :SubhaloMassInHalfRadType,
        :MassInHalfRadType,
        :msub_rhalf_type,
    )
    add_property!(c, "SubhaloMassInMaxRad", _MASS, :SubhaloMassInMaxRad, :MassInMaxRad, :msub_rmax)
    add_property!(
        c,
        "SubhaloMassInMaxRadType",
        _MASS,
        _type_names(kind),
        :SubhaloMassInMaxRadType,
        :MassInMaxRadType,
        :msub_rmax_type,
    )
    add_property!(c, "SubhaloMassInRad", _MASS, :SubhaloMassInRad, :MassInRad, :msub_2rhalf)
    add_property!(
        c,
        "SubhaloMassInRadType",
        _MASS,
        _type_names(kind),
        :SubhaloMassInRadType,
        :MassInRadType,
        :msub_2rhalf_type,
    )
    add_property!(c, "SubhaloSFRinHalfRad", _SFR, :SubhaloSFRinHalfRad, :SFRinHalfRad, :sfr_rhalf)
    add_property!(c, "SubhaloSFRinMaxRad", _SFR, :SubhaloSFRinMaxRad, :SFRinMaxRad, :sfr_rmax)
    add_property!(c, "SubhaloSFRinRad", _SFR, :SubhaloSFRinRad, :SFRinRad, :sfr_2rhalf)
    add_property!(
        c,
        "SubhaloStarMetalFractions",
        _NONE,
        _elements(kind),
        :SubhaloStarMetalFractions,
        :StarMetalFractions,
        :star_metal_fractions,
        :star_zfrac,
    )
    add_property!(
        c,
        "SubhaloStarMetalFractionsHalfRad",
        _NONE,
        _elements(kind),
        :SubhaloStarMetalFractionsHalfRad,
        :StarMetalFractionsHalfRad,
        :star_metal_fractions_rhalf,
        :star_zfrac_rhalf,
    )
    add_property!(
        c,
        "SubhaloStarMetalFractionsMaxRad",
        _NONE,
        _elements(kind),
        :SubhaloStarMetalFractionsMaxRad,
        :StarMetalFractionsMaxRad,
        :star_metal_fractions_rmax,
        :star_zfrac_rmax,
    )
    add_property!(
        c,
        "SubhaloStarMetallicity",
        _NONE,
        :SubhaloStarMetallicity,
        :StarMetallicity,
        :star_metallicity,
        :star_met,
    )
    add_property!(
        c,
        "SubhaloStarMetallicityHalfRad",
        _NONE,
        :SubhaloStarMetallicityHalfRad,
        :StarMetallicityHalfRad,
        :star_metallicity_rhalf,
        :star_met_rhalf,
    )
    add_property!(
        c,
        "SubhaloStarMetallicityMaxRad",
        _NONE,
        :SubhaloStarMetallicityMaxRad,
        :StarMetallicityMaxRad,
        :star_metallicity_rmax,
        :star_met_rmax,
    )
    add_property!(
        c,
        "SubhaloStellarPhotometrics",
        _NONE,
        _BANDS,
        :SubhaloStellarPhotometrics,
        :StellarPhotometrics,
        :stellar_photometrics,
        :mag,
    )
    add_property!(
        c,
        "SubhaloStellarPhotometricsMassInRad",
        _MASS,
        :SubhaloStellarPhotometricsMassInRad,
        :StellarPhotometricsMassInRad,
        :stellar_photometrics_massinrad,
        :msub_rmag,
    )
    add_property!(
        c,
        "SubhaloStellarPhotometricsRad",
        _POS,
        1,
        :SubhaloStellarPhotometricsRad,
        :StellarPhotometricsRad,
        :stellar_photometrics_rad,
        :rmag,
    )
    add_property!(c, "SubhaloWindMass", _MASS, :SubhaloWindMass, :WindMass, :wind_mass, :mwind)
    add_property!(
        c,
        "SubhaloOrigHaloID",
        _NONE,
        :SubhaloOrigHaloID,
        :OrigHaloID,
        :orig_halo_id,
        :orig_id,
        :original_halo_id,
    )
    add_property!(c, "SubhaloOffsetType", _NONE, :SubhaloOffsetType, :OffsetType, :offset_type)
    add_property!(c, "SubhaloLengthType", _NONE, :SubhaloLengthType, :LengthType, :length_type)
    add_property!(
        c,
        "TracerLengthType",
        _NONE,
        :TracerLengthType,
        :SubhaloTracerLengthType,
        :tracer_length_type,
    )
    add_property!(
        c,
        "TracerOffsetType",
        _NONE,
        :TracerOffsetType,
        :SubhaloTracerOffsetType,
        :tracer_offset_type,
    )
    add_property!(c, "SubhaloVelDisp", _PHYSVEL, 1, :veldisp, :SubhaloVelDisp, :VelDisp)
    return c
end


## merger trees
# The properties of the nodes of the merger trees that the group catalogs do not have. All other fields of the merger
# trees have the names and units of the fields of the group catalogs.
function _default_tree_config()
    c = PropertyConfig{String}()
    # the mass of the particles that SubLink follows, unlike SubhaloMass, whose identifiers include :Mass
    add_property!(c, "Mass", _MASS, :tree_mass)
    add_property!(c, "MassHistory", _MASS, :MassHistory, :mass_history)
    for field in (
        "NumParticles",
        "SubhaloIDRaw",
        # the links between the nodes
        "SubhaloID",
        "TreeID",
        "RootDescendantID",
        "MainLeafProgenitorID",
        "LastProgenitorID",
        "FirstProgenitorID",
        "NextProgenitorID",
        "DescendantID",
        "FirstSubhaloInFOFGroupID",
        "NextSubhaloInFOFGroupID",
        "FirstProgenitor",
        "NextProgenitor",
        "Descendant",
        "FirstHaloInFOFGroup",
        "NextHaloInFOFGroup",
        # the snapshot, subhalo, and file of the group catalog of the node
        "SnapNum",
        "SubfindID",
        "SubhaloNumber",
        "FileNr",
    )
        add_property!(c, field, _NONE, Symbol(field))
    end
    return c
end
