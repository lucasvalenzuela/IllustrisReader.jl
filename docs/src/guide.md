```@meta
CurrentModule = IllustrisReader
```

# Guide

This guide covers what is specific to IllustrisTNG: how a simulation is set up and how its snapshots, particles, halos,
and merger trees are found and read.

IllustrisReader re-exports CosmoReaderBase, CosmoParticles, Unitful, and UnitfulAstro. It also exports the module
[`ConfigManager`](@extref CosmoReaderBase.ConfigManager) of CosmoReaderBase, whose functions change the particle,
halo, and subhalo configs.


## First steps

This example reads halo properties, the star particles of a halo, and the stellar mass of a subhalo along its main
branch in the merger tree:
```julia
using IllustrisReader

sim = TNG50(1)
snapshot = get_nearest_snapshot(sim, 0.0; forcesnap=true, forcesub=true)
redshift(snapshot)   # the redshift of the snapshot nearest to z = 0

# positions, masses, and radii of the halos, in kpc and M☉
halos = read_halos(snapshot, [:pos, :m200_crit, :r200_crit])

# the star particles of the first halo, with positions relative to its center
halo = Halo(snapshot, 0)                 # IDs start at 0
typeprops = [:stars => [:pos, :mass]]    # pairs of a particle type and its properties
read_particles!(halo, typeprops; shift_to_center=true)
halo[:stars][:mass]

# only the star particles of the halo within a sphere of radius 50 kpc around its center
read_particles!(halo, typeprops, CosmoSphere(50.0); shift_to_center=true)

# the stellar mass of the main subhalo of the halo along its main branch
subhalo = get_main_subhalo(halo)
[read_prop(s, :smst)[:stars] for s in main_branch(subhalo)]
```
These functions are described in the [Quick Start](@extref CosmoReaderBase Quick-Start) of CosmoReaderBase, e.g.,
[Reading the Particles of a Halo](@extref CosmoReaderBase Reading-the-Particles-of-a-Halo).


## Creating a simulation

[`TNG50`](@ref), [`TNG100`](@ref), and [`TNG300`](@ref) return the simulations of IllustrisTNG. Their arguments are the
resolution level, where 1 is the highest resolution, and the type of the run, `:bao` for the run with baryons (the
default) or `:dm` for the dark-matter-only run:
```julia
using IllustrisReader

sim = TNG50(1)         # TNG50-1
sim = TNG100(3, :dm)   # TNG100-3-Dark
```
[`TNGCluster()`](@ref TNGCluster) returns TNG-Cluster, and [`Illustris`](@ref) the original Illustris simulations, e.g.,
`Illustris(3, :dm)` for Illustris-3-Dark.

The directory of a simulation has its name, e.g., `TNG50-1` or `TNG100-3-Dark`, and is looked for
- in the directory given by the environment variable `TNG_DIR`, if it is set, which has to exist;
- otherwise in `~/sims.TNG`.

For the original Illustris simulations, these are `ILLUSTRIS_DIR` and `~/sims.illustris`.

The keyword argument `dir` gives the directory of the simulation itself, e.g.,
`TNG50(1; dir="path/to/TNG50-1")`. These functions create a simulation once for each directory and return the same
simulation when they are called again.

[`IllustrisSimulation`](@ref) creates a simulation from any directory with the same layout. Its keyword arguments are
passed to [`IllustrisReaderConfig`](@ref), e.g., to change the configs (see [Adapting the config](@ref)):
```julia
sim = IllustrisSimulation("path/to/simulation"; name="Box")
```
The files of the original Illustris simulations and of TNG-Cluster differ from the ones of the other simulations in some
fields and particle types. Their configs are the defaults of the keyword arguments `kind=:illustris` and `kind=:zoom`:
```julia
sim = IllustrisSimulation("path/to/Illustris-1"; kind=:illustris)
```
The keyword argument `name` is used when printing and defaults to the name of the directory. The simulation stores the
absolute path of the directory, with symbolic links resolved.

### Files

IllustrisReader expects the files in the layout of the IllustrisTNG data release. The files of snapshot 99, e.g.,
are:

| Files                                                             | Used for                                                    |
|:------------------------------------------------------------------|:------------------------------------------------------------|
| `output/snapdir_099/snap_099.0.hdf5`, `snap_099.1.hdf5`, …        | particles                                                   |
| `output/groups_099/fof_subhalo_tab_099.0.hdf5`, …                 | halos and subhalos                                          |
| `postprocessing/offsets/offsets_099.hdf5`                         | particles of a halo or subhalo, merger trees                |
| `postprocessing/trees/SubLink/tree_extended.0.hdf5`, …            | SubLink merger tree                                         |
| `postprocessing/trees/SubLink_gal/tree_extended.0.hdf5`, …        | SubLink_gal merger tree                                     |
| `postprocessing/trees/LHaloTree/trees_sf1_099.0.hdf5`, …          | LHaloTree merger tree                                       |

Only the directory `output` has to exist to create a simulation. Reading data whose files are missing throws an error.
The offsets files also hold the numbers of halos and subhalos in the files of the group catalogs. Without them, these
numbers are read from the headers of all files of a group catalog, which takes longer.


## Snapshots

A snapshot can have particle files, a group catalog, or both, which [`has_snapdata`](@ref) and [`has_subdata`](@ref)
tell you. [`get_first_snapshot`](@extref CosmoReaderBase.get_first_snapshot),
[`get_last_snapshot`](@extref CosmoReaderBase.get_last_snapshot),
[`get_nearest_snapshot`](@extref `CosmoReaderBase.get_nearest_snapshot-Tuple{CosmoReaderBase.AbstractCosmoSimulation, Real}`),
[`snapshots`](@extref CosmoReaderBase.snapshots), [`prev_snapshot`](@extref CosmoReaderBase.prev_snapshot), and
[`next_snapshot`](@extref CosmoReaderBase.next_snapshot) return snapshots that have at least one of them. Pass
`forcesnap=true` to require particle files and `forcesub=true` to require a group catalog.
[`get_snapshot(sim, id)`](@extref `CosmoReaderBase.get_snapshot-Tuple{CosmoReaderBase.AbstractCosmoSimulation, Any}`)
throws an error for an ID without particle files or a group catalog:
```jldoctest guide; setup = :(using IllustrisReader; sim = IllustrisSimulation(Main.IllustrisReaderDocs.DIR; name="Box"))
julia> get_snapshotid.(snapshots(sim))
3-element Vector{Int64}:
 97
 98
 99

julia> get_snapshotid.(snapshots(sim; forcesnap=true))
2-element Vector{Int64}:
 98
 99
```


## Reading particles

The particle types are `:gas` (type 0 in the files), `:dm` (1), `:tracers` (3), `:stars` and `:wind` (both 4), and `:bh`
(5). TNG-Cluster also has `:bound1` (2), see [TNG-Cluster](@ref).

The files store the wind particles, gas in the wind phase, together with the stars as type 4. IllustrisReader separates
them by the field `GFM_StellarFormationTime`, which is at most 0 for wind particles: `:stars` has only the stars, and
`:wind` only the wind particles. To get all particles of type 4, request both types:
```jldoctest guide
julia> snapshot = get_snapshot(sim, 99);

julia> read_particles(snapshot, [:stars => [:pos, :mass], :wind => [:pos, :mass]])
SimulationParticleCollection at z = 0.0 in Box
stars: 11 Particles
 mass pos
wind: 4 Particles
 mass pos
```

[`read_particles(snapshot)`](@extref CosmoReaderBase.read_particles) and `read_particles(snapshot, type)` read all the
properties of the particle config that the files have. For the large simulations, this can need more memory than is
available, so request only the types and properties that you need. Request them in one call, since each call opens the
files again.

To try out code on a large simulation, read only some of the files of a snapshot with the keyword argument `files`, e.g.,
the first two (see [`read_particles`](@ref CosmoReaderBase.read_particles(::IllustrisSnapshot, ::AbstractVector{<:Union{Tuple,Pair}}))):
```julia
read_particles(snapshot, [:gas => [:pos, :mass]]; files=2)
```
The particles of large halos come first in the files, so these particles are not a random sample of the simulation.

The masses of the dark matter particles are equal and given in the header. They are a `Fill` array of
[FillArrays.jl](https://github.com/JuliaArrays/FillArrays.jl):
```jldoctest guide
julia> pc = read_particles(snapshot, [:dm => [:id, :mass]]; units=:sim);

julia> pc[:dm][:mass]
60-element Fill{Float64}, with entries equal to 0.5
```

Properties with several values per particle and row names, such as the mass fractions of the elements `:zsfrac`, are
[`NamedRowArray`](@extref NamedRowArrays.NamedRowArray)s, whose rows you select by name:
```julia
pc = read_particles(snapshot, [:stars => [:zsfrac]])
pc[:stars][:zsfrac][:Fe, :]   # the iron mass fractions of the star particles
```

Mini snapshots have only some of the properties of full snapshots. Requesting a property that the files do not have
throws an error.

### Particles of halos and subhalos

The particles in the files are sorted by halo and subhalo.
[`read_particles!(halo, typeprops)`](@extref CosmoReaderBase.read_particles!) therefore reads only the particles of the
halo or subhalo, which it finds with the offsets file of the snapshot:
```jldoctest guide
julia> halo = Halo(snapshot, 0);

julia> read_particles!(halo, [:gas => [:pos, :mass]]);

julia> length(halo[:gas][:mass])
20
```
A radius after the properties, such as `:r200_crit`, does not change which particles are read, since all particles of
the halo are read directly. To select the particles within a radius, pass a sphere, e.g.,
[`CosmoSphere(50.0)`](@extref CosmoParticles.CosmoSphere).

The tracers of a halo can only be read this way in the last snapshot of TNG-Cluster. In all others, the tracers are not
ordered by halo in the files, so requesting `:tracers` for a halo throws an error. Read the tracers of the snapshot
instead and select the ones whose `:ParentID` is the ID of a particle of the halo:
```julia
tracers = read_particles(snapshot, [:tracers => [:TracerID, :ParentID]])[:tracers]
ids = Set(read_particle_ids(halo))
tracers[:TracerID][in.(tracers[:ParentID], Ref(ids))]
```

### Particles in a volume

Pass a volume to read all particles in it, whether or not they belong to a halo:
```julia
sphere = CosmoSphere([1000.0, 2000.0, 3000.0], 500.0)   # center and radius in kpc
read_particles(snapshot, [:gas => [:pos, :mass]], sphere)

# the same around the center of a halo
read_particles!(halo, [:gas => [:pos, :mass]], CosmoSphere(500.0); readall=true)
```
The files have no spatial index, so this reads the positions of all particles of the requested types to select those in
the volume. For the large simulations, this takes much longer than reading the particles of a halo.


### TNG-Cluster

TNG-Cluster consists of zoom-in simulations of 352 galaxy clusters, which are combined in one box. The low-resolution
dark matter outside of the high-resolution regions has the particle type `:bound1`, as the type 2 in GadgetReader. Only
the high-resolution regions around the clusters can be analyzed, not all halos or the whole box. The halos that the
simulations are centered on have a positive `:zoom_target`:
```julia
sim = TNGCluster()
snapshot = get_snapshot(sim, 99)
halos = read_halos(snapshot, [:zoom_target, :m200_crit, :cont_frac_num])
targets = halos.id[halos.zoom_target .> 0]
```
`:cont_frac_num` and `:cont_frac_mass` give the number and mass of the low-resolution particles of a halo relative to the
high-resolution ones.

The particles of the zoom-in simulation with the 0-based number `i` are in two files, `i` with the particles in halos and
`i + 352` with all others:
```julia
read_particles(snapshot, [:gas => [:pos, :mass]]; files=[i, i + 352])
```


## Halos and subhalos

The halos of a snapshot are the friends-of-friends groups in its group catalog, and the subhalos are the gravitationally
bound structures that Subfind identifies within them. Their IDs are the 0-based indices in the snapshot, as in the
files: `Halo(snapshot, 0)` is the first halo and `Subhalo(snapshot, 0)` the first subhalo. Subhalo IDs count through all
subhalos of the snapshot, not per halo. [`read_halos`](@extref CosmoReaderBase.read_halos) and
[`read_subhalos`](@extref CosmoReaderBase.read_subhalos) return the IDs as `:id`, so the first halo of the result,
`halos[1]`, has the ID 0:
```jldoctest guide
julia> halos = read_halos(snapshot, [:m200_crit]);

julia> halos[:id]
3-element Vector{Int64}:
 0
 1
 2
```
Pass a vector of IDs as the last argument to read only some halos, e.g., `read_halos(snapshot, [:m200_crit], 0:99)`.
This is much faster than reading the properties of many halos one by one with
[`read_prop`](@extref `CosmoReaderBase.read_prop-Tuple{CosmoReaderBase.AbstractHalo, Symbol}`).

Properties by particle type are also [`NamedRowArray`](@extref NamedRowArrays.NamedRowArray)s:
```jldoctest guide
julia> masses = read_prop(Subhalo(snapshot, 0), :smst; units=:sim);

julia> masses[:dm]
2.0f0
```
The group catalogs count the wind particles as `:gas` in the masses by particle type, such as `:SubhaloMassType`, but as
`:stars` in the numbers of particles, `:GroupLenType` and `:SubhaloLenType`. The masses of the wind particles are
`:GroupWindMass` and `:SubhaloWindMass`.

[`has_prop(halo, prop)`](@extref `CosmoReaderBase.has_prop-Tuple{CosmoReaderBase.AbstractHalo, Symbol}`) returns whether
the group catalog of the snapshot has a property.

[`get_parent_subhalo`](@extref CosmoReaderBase.get_parent_subhalo) returns `nothing` for the main subhalo of a halo. In
a few halos, the field `SubhaloParent` gives the main subhalo another subhalo as its parent; IllustrisReader ignores
this.


## Merger trees

[`get_tree(sim)`](@ref CosmoReaderBase.get_tree(::IllustrisSimulation)) returns the SubLink merger tree, and
`get_tree(sim; type=:lhalotree)` the LHaloTree merger tree. The functions that traverse the trees take subhalos and
halos, and use the SubLink tree unless they are given `type`:
```jldoctest guide
julia> subhalo = Subhalo(snapshot, 0);

julia> progenitor = first_progenitor(subhalo)
Subhalo 0 at z = 1.0 in Box

julia> first_progenitor(subhalo; type=:lhalotree)
Subhalo 0 at z = 1.0 in Box

julia> descendant(progenitor) == subhalo
true
```
The simulations with baryons also have a version of SubLink that follows the stars and star-forming gas of the subhalos
instead of their dark matter, `type=:sublink_gal`. Its files are not part of the public data release, and subhalos without
stars and star-forming gas are not in this tree.

All functions that traverse the trees are introduced in the
[Quick Start](@extref CosmoReaderBase Working-with-Merger-Trees) of CosmoReaderBase.

The nodes of the trees have the properties of the subhalos and halos that the tree files include. A name that both have,
e.g., `:pos`, is the property of the subhalo; the one of the halo is given by the name of its field, e.g., `:GroupPos`.
SubLink also has `:tree_mass`, the mass `Mass` of the particles that it follows, and `:MassHistory`, the sum of these
masses along the main branch.

### Reading many nodes

The functions that go from node to node read the links of the tree when they need them. For many nodes, e.g., all
mergers of a massive subhalo,
[`read_tree`](@extref `MergerTreeInterface.read_tree-Tuple{CosmoReaderBase.AbstractHalo, Any}`) is faster, since it
reads the nodes together. It returns the last descendant of the subhalo and all its progenitors as columns:
```jldoctest guide
julia> tree = read_tree(subhalo, [:vmax])
SimulationColumnTree with 3 nodes of Box
 first_progenitor descendant next_progenitor_sibling vmax

julia> node = get_tree_node(tree, subhalo);

julia> [n.vmax for n in first_progenitors_and_self(node)]
2-element Vector{Float32}:
 200.0
 200.0
```
Pass all properties that you need in one call, in the units that you need.

[`halos_in_fof(get_tree_node(subhalo))`](@extref MergerTreeInterface.halos_in_fof) returns the nodes of the subhalos in
the same halo, which `read_tree` does not include. In SubLink, they are sorted by decreasing `:MassHistory`, which can
differ from the order in the group catalog, and subhalos that are not in the tree are missing.


## Units

The reading functions return physical values by default: masses in M☉, lengths in kpc, and velocities in km/s,
without factors of h. Pass `units=:comoving` for comoving values or `units=:sim` for the values as stored in the
files (simulation units). Pass `unitful=true` to attach the units, see the
[Quick Start](@extref CosmoReaderBase Quick-Start) of CosmoReaderBase. The tables in [Properties](@ref) list the unit
of each property.

The simulation units are 1e10 M☉/h for masses, comoving kpc/h for lengths, and km/s for velocities, with the exceptions
given in the [data specification](https://www.tng-project.org/data/docs/specifications/) of IllustrisTNG. For example,
the particle velocities in the files are the peculiar velocities divided by √a, and the velocities of the halos are the
peculiar velocities times a. The default configs take this into account, so that the velocities in physical units are
peculiar velocities for particles, halos, and subhalos.

The conversions of some properties need a remark:
- The accretion rates of the black holes are in M☉/yr. The factor uses the exact unit of time kpc/(km/s) = 0.97779 Gyr,
  which the data specification rounds to 0.978 Gyr.
- The magnetic fields are in Gauss.
- The energies injected by the black holes are in M☉ (km/s)^2.
- `BH_BPressure` is the magnetic pressure B²/8π of the gas around a black hole, in the same units as `BH_Pressure`. The
  conversion scales it as the square of `MagneticField`, h²/a⁴. The data specification gives other powers of h and a,
  which do not agree with the magnetic fields of the gas in TNG50.
- `MagneticFieldDivergence` is in Gauss/kpc. The conversion scales it as `MagneticField` divided by a length, h²/a³, while
  the data specification gives h³.
- `BirthVel` is the peculiar velocity of a star at its formation times the scale factor at that time. It is returned as
  stored in the files, in km/s, since the scale factor differs between the stars. Divide by the scale factors for the
  peculiar velocities: `stars[:BirthVel] ./ stars[:a_form]'`.
- `:Volume` of the gas in the original Illustris simulations is in kpc³.
- `TimeStep` is returned as stored in the files, since its units are not documented.
- `GFM_StellarFormationTime` is the scale factor at which a star formed.

The box of a simulation,
[`boxlengths(sim)`](@extref `CosmoReaderBase.boxlengths-Tuple{CosmoReaderBase.AbstractCosmoSimulation}`) and
[`boxcorners(sim)`](@extref `CosmoReaderBase.boxcorners-Tuple{CosmoReaderBase.AbstractCosmoSimulation}`), is given in
comoving units (the default) or with `units=:sim`. Its physical size depends on the redshift, so use
`boxlengths(snapshot)` for physical units.


## Properties

The particle, halo, and subhalo configs map each field in the files to identifiers, the `Symbol`s that you pass to the
reading functions. All identifiers of a field read the same data. Each field has:
- its name in the files, e.g., `:Coordinates`;
- a lowercase identifier, e.g., `:pos`;
- where they exist, further aliases, such as the block name in the output of Gadget, e.g., `:POS`.

The tables below list the fields of the default configs of IllustrisTNG with their identifiers, their physical units, and the row
names of fields with several values per particle or halo. A simulation or snapshot can have only some of the fields.
[`particle_properties(snapshot)`](@extref CosmoReaderBase.particle_properties),
[`halo_properties(snapshot)`](@extref CosmoReaderBase.halo_properties), and
[`subhalo_properties(snapshot)`](@extref CosmoReaderBase.subhalo_properties) return the same tables for the config of a
simulation, including its changes.

```@setup tables
using IllustrisReader, Markdown

function proptable(rows)
    lines = ["| Field | Identifiers | Unit | Row names |", "|:--|:--|:--|:--|"]
    for row in sort(rows; by=row -> string(row.prop))
        identifiers = join(("`:$id`" for id in row.identifiers), ", ")
        unit = isnothing(row.unit) ? "" : "$(row.unit)"
        rownames = isnothing(row.rownames) ? "" : join(("`:$name`" for name in row.rownames), ", ")
        push!(lines, "| `$(row.prop)` | $identifiers | $unit | $rownames |")
    end
    return Markdown.parse(join(lines, "\n"))
end

config = IllustrisReaderConfig(; name="Box")
```

The original Illustris simulations also have the particle properties `:NumTracers`, `:SmoothingLength`, `:Volume`,
`:BH_Mass_ini`, and `:BH_Mass_bubbles`, and their mass fractions of the elements do not have the row `:Ej`.

### Particles
```@example tables
proptable(particle_properties(config)) # hide
```

### Halos
```@example tables
proptable(halo_properties(config)) # hide
```

### Subhalos
```@example tables
proptable(subhalo_properties(config)) # hide
```


## Adapting the config

The particle, halo, and subhalo configs map identifiers to fields and give their units. Change them with the
functions of [`ConfigManager`](@extref CosmoReaderBase.ConfigManager), e.g.,
[`add_property!`](@extref CosmoReaderBase.ConfigManager.add_property!),
[`add_identifier!`](@extref CosmoReaderBase.ConfigManager.add_identifier!), and
[`set_units!`](@extref CosmoReaderBase.ConfigManager.set_units!), and pass them to `IllustrisSimulation`. The
config of the simulation stores copies, so later changes to your objects have no effect on it.
```julia
using IllustrisReader

pc = IllustrisReader.default_particle_config()
# a field that the default config does not have, read in simulation units
ConfigManager.add_property!(pc, "MyField", (nothing, nothing), :myfield)
# another identifier of a field
ConfigManager.add_identifier!(pc, "GFM_Metallicity", :Z)

sim = IllustrisSimulation("path/to/TNG50-1"; particle_config=pc)
```
To change the config of an existing simulation, such as `TNG50(1)`, change its fields, e.g.,
`CosmoReaderBase.get_config(sim).particle_config`.

The units of a field are a tuple `(factor, unit)`:
- `factor` converts the values in the files into comoving values in `unit`. It is `nothing` if the files already
  store the values in `unit`, or else a function of the snapshot parameters `p`, with the Hubble parameter `p.h0`
  and the redshift `p.z`.
- Fields with the units `(nothing, nothing)` are always returned as stored in the files.

Physical values are the comoving values times a^d, where a is the scale factor and d is the distance exponent of the
field (1 for lengths, -3 for densities), an optional argument of `add_property!`.


## Objects kept in memory

A simulation keeps what it reads once in memory, such as the list of snapshots, their headers, and the blocks of the
merger trees that were used last. If files are added while Julia is running, e.g., during a download, remove these
objects with [`IllustrisReader.clear_cache!(sim)`](@ref clear_cache!), so that the files are looked for again.
[`IllustrisReader.clear_runs!()`](@ref clear_runs!) removes the simulations that `TNG50` and the other functions keep.
