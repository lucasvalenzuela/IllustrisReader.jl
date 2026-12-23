```@meta
CurrentModule = IllustrisReader
```

# Guide

## First steps

```julia
using IllustrisReader

sim = TNG50(1)
snapshot = get_snapshot(sim, 99)   # the last snapshot, at z = 0

# positions, masses, and radii of all halos, in kpc and M☉
halos = read_halos(snapshot, [:pos, :m200_crit, :r200_crit])
halos.m200_crit

# the star particles of the first halo, with positions relative to its center
halo = Halo(snapshot, 0)                 # IDs start at 0
typeprops = [:stars => [:pos, :mass]]    # pairs of a particle type and its properties
read_particles!(halo, typeprops; shift_to_center=true)
halo.stars.mass

# only the star particles of the halo within 50 kpc of its center
read_particles!(halo, typeprops, CosmoSphere(50.0); shift_to_center=true)

# the stellar mass of the main subhalo of the halo along its main branch
branch = main_branch(get_tree_node(get_main_subhalo(halo)))
read_prop(branch, :smst)[:stars, :]
```
The functions used here come from CosmoReaderBase, which IllustrisReader exports along with CosmoParticles, Unitful, and
UnitfulAstro. Its [Quick Start](@extref CosmoReaderBase Quick-Start) explains them in more detail.


## Creating a simulation

```julia
sim = TNG50(1)            # TNG50-1
sim = TNG100(3, :dm)      # TNG100-3-Dark
sim = TNGCluster()        # TNG-Cluster
sim = Illustris(1)        # Illustris-1
```
The first argument of [`TNG50`](@ref), [`TNG100`](@ref), [`TNG300`](@ref), and [`Illustris`](@ref) is the resolution
level, where 1 is the highest resolution. The second one is `:bao` for the run with baryons (the default) or `:dm` for
the dark-matter-only run. The last snapshot of the IllustrisTNG simulations and TNG-Cluster is 99, that of the original
Illustris simulations is 135.

On the [JupyterLab server of IllustrisTNG](https://www.tng-project.org/data/lab/), this works without any setup. The
simulations are in `~/sims.TNG` and `~/sims.illustris` there, which is where IllustrisReader looks for them.

On other computers, use the same directories, or set the environment variables `TNG_DIR` and `ILLUSTRIS_DIR` to the ones
that hold your simulations. Each simulation has a directory with its name, e.g., `TNG50-1` or `TNG100-3-Dark`. You can
also give the directory of a simulation directly:
```julia
sim = TNG50(1; dir="path/to/TNG50-1")
sim = IllustrisSimulation("path/to/simulation"; name="Box")
```
[`IllustrisSimulation`](@ref) reads any simulation with the same file layout. If it is one of the original Illustris
simulations or TNG-Cluster, add `kind=:illustris` or `kind=:zoom`, since some of their fields and particle types differ.

### Files

If you download the data, you only need the files for what you want to read. For snapshot 99, these are:

| To read                      | Files                                                                                   |
|:-----------------------------|:----------------------------------------------------------------------------------------|
| particles                    | `output/snapdir_099/snap_099.0.hdf5`, `snap_099.1.hdf5`, …                              |
| halos and subhalos           | `output/groups_099/fof_subhalo_tab_099.0.hdf5`, …                                       |
| particles of a halo          | both of the above and `postprocessing/offsets/offsets_099.hdf5`                         |
| merger trees                 | the group catalog, the offsets file, and the files of one of the trees                  |
| – SubLink                    | `postprocessing/trees/SubLink/tree_extended.0.hdf5`, …                                  |
| – SubLink_gal                | `postprocessing/trees/SubLink_gal/tree_extended.0.hdf5`, …                              |
| – LHaloTree                  | `postprocessing/trees/LHaloTree/trees_sf1_099.0.hdf5`, …                                |

Download all files of a snapshot, group catalog, or merger tree, not only some of them. The offsets files are also
useful if you only read halos: without them, the first read from a snapshot opens every file of its group catalog.


## Snapshots

```jldoctest guide; setup = :(using IllustrisReader; sim = IllustrisSimulation(Main.IllustrisReaderDocs.DIR; name="Box"))
julia> get_snapshotid.(snapshots(sim))
3-element Vector{Int64}:
 97
 98
 99

julia> snapshot = get_nearest_snapshot(sim, 0.0)
Snapshot 99 of Box at z = 0.0
 available: particle data and group catalog

julia> prev_snapshot(snapshot)
Snapshot 98 of Box at z = 1.0
 available: particle data and group catalog
```
Some snapshots may have only a group catalog, e.g., if you did not download the particles. Pass `forcesnap=true` to the
functions that find snapshots to skip the ones without particles, or `forcesub=true` to skip the ones without a group
catalog:
```jldoctest guide
julia> get_snapshotid.(snapshots(sim; forcesnap=true))
2-element Vector{Int64}:
 98
 99
```
For a single snapshot, use [`has_snapdata`](@ref CosmoReaderBase.has_snapdata(::IllustrisSnapshot)) and
[`has_subdata`](@ref CosmoReaderBase.has_subdata(::IllustrisSnapshot)).


## Reading particles

```jldoctest guide
julia> snapshot = get_snapshot(sim, 99);

julia> pc = read_particles(snapshot, [:gas => [:pos, :mass], :dm => [:mass]])
SimulationParticleCollection at z = 0.0 in Box
dm: 60 Particles
 mass
gas: 35 Particles
 mass pos

julia> size(pc.gas.pos)
(3, 35)
```
The particle types are:

| Type                 | Particles                                     | Type in the files |
|:---------------------|:----------------------------------------------|:------------------|
| `:gas`               | gas cells                                     | 0                 |
| `:dm`                | dark matter                                   | 1                 |
| `:bound1`            | low-resolution dark matter (only TNG-Cluster) | 2                 |
| `:tracers`           | Monte Carlo tracers                           | 3                 |
| `:stars`             | stars                                         | 4                 |
| `:wind`              | gas in the wind phase                         | 4                 |
| `:bh`                | black holes                                   | 5                 |

The files store stars and wind particles together. IllustrisReader separates them, so `:stars` has no wind particles. The
names of the properties are listed in [Properties](@ref).

A snapshot of a large simulation does not fit into memory, so request only the properties that you need, in a single call.
While you write your code, you can read a part of the snapshot with the keyword argument `files`, here the first two
files:
```julia
read_particles(snapshot, [:gas => [:pos, :mass]]; files=2)
```
The most massive halos are in the first files, so this is not a random sample of the particles.

The mass fractions of the elements, `:zsfrac`, and other properties with named rows can be indexed by the names:
```julia
stars = read_particles(snapshot, :stars, [:zsfrac]).stars
stars.zsfrac[:Fe, :]   # the iron mass fractions
```

Mini snapshots have fewer properties than full snapshots. Requesting a missing one throws an error.

### Particles of halos and subhalos

```jldoctest guide
julia> halo = Halo(snapshot, 0);

julia> read_particles!(halo, [:gas => [:pos, :mass]]);

julia> length(halo.gas.mass)
20
```
This is fast even in the largest simulations, because the particles in the files are sorted by halo and subhalo. All
particles of the halo are read. A radius such as `:r200_crit` after the properties has no effect; pass a sphere like
[`CosmoSphere(50.0)`](@extref CosmoParticles.CosmoSphere) to select the particles close to the center.

`shift_to_center=true` only shifts the positions `:pos`. Other properties with positions, `:CenterOfMass` of the gas cells
and `:BirthPos` of the stars, remain positions in the box.

Tracers follow the flow of gas, also into stars, wind particles, and black holes. The particle that holds a tracer in a
snapshot has the ID `:ParentID`. Tracers are not sorted by halo, except in the last snapshot of TNG-Cluster, so
requesting `:tracers` for a halo throws an error in all other snapshots. Use [`IllustrisReader.read_tracers`](@ref)
instead, which finds them by the IDs of the particles that hold them:
```julia
halo.tracers = IllustrisReader.read_tracers(halo, [:TracerID, :ParentID])
```
Add the tracers to the halo after its other particles, since `read_particles!` replaces everything that the halo holds.

`read_tracers` searches all tracers of the snapshot, one file at a time. They fit into memory this way, but it takes long
in the large simulations. For several halos, combine the IDs of their particles and search only once:
```julia
ids = reduce(vcat, [read_particle_ids(Halo(snapshot, id)) for id in 100:109])
IllustrisReader.read_tracers(snapshot, [:TracerID, :ParentID], ids)
```
`read_particle_ids` includes the dark matter particles, which never hold tracers. For massive halos, save memory by
reading only the `:id` of the types `:gas`, `:stars`, `:wind`, and `:bh`.

### Particles in a volume

```julia
# all gas cells within 500 kpc of a position, in a halo or not
sphere = CosmoSphere([1000.0, 2000.0, 3000.0], 500.0)
read_particles(snapshot, [:gas => [:pos, :mass]], sphere)

# the same around the center of a halo
read_particles!(halo, [:gas => [:pos, :mass]], CosmoSphere(500.0); readall=true)
```
This is slow in the large simulations, since it has to read the positions of all gas cells in the snapshot.

### TNG-Cluster

TNG-Cluster combines zoom-in simulations of 352 galaxy clusters in one box. Only the high-resolution regions around the
clusters are meant to be analyzed. The halos at their centers have a positive `:zoom_target`:
```julia
sim = TNGCluster()
snapshot = get_snapshot(sim, 99)
halos = read_halos(snapshot, [:zoom_target, :m200_crit, :cont_frac_num])
targets = halos.id[halos.zoom_target .> 0]
```
The low-resolution dark matter outside of these regions has the type `:bound1`. `:cont_frac_num` and `:cont_frac_mass`
compare the number and mass of its particles in a halo with those of the high-resolution particles.

Each zoom-in simulation has two files in a snapshot: file `i` (counted from 0) has the particles in halos, and file
`i + 352` the others.
```julia
read_particles(snapshot, [:gas => [:pos, :mass]]; files=[i, i + 352])
```


## Halos and subhalos

```jldoctest guide
julia> halos = read_halos(snapshot, [:pos, :m200_crit]);

julia> halos.id
3-element Vector{Int64}:
 0
 1
 2

julia> subhalos = read_subhalos(snapshot, [:vmax], [0, 3]);   # only the subhalos 0 and 3

julia> length(subhalos.vmax)
2
```
Halos are the friends-of-friends groups in the group catalog, and subhalos the bound structures that Subfind finds in
them. As in the files, their IDs start at 0 and count through the whole snapshot. The first halo is
`Halo(snapshot, 0)`, although its values are at index 1 of the arrays.

[`read_prop`](@extref `CosmoReaderBase.read_prop-Tuple{CosmoReaderBase.AbstractHalo, Symbol}`) reads a property of a
single halo. For many halos, use `read_halos` or `read_subhalos`, since `read_prop` opens a file every time.
```jldoctest guide
julia> masses = read_prop(Subhalo(snapshot, 0), :smst; units=:sim);   # masses by particle type

julia> masses[:dm]
2.0f0
```
The group catalogs treat wind particles in two ways: masses by particle type, like `:SubhaloMassType`, count them as
`:gas`, but the numbers of particles, like `:SubhaloLenType`, count them as `:stars`. Their masses alone are
`:GroupWindMass` and `:SubhaloWindMass`.

[`get_subhalos`](@extref CosmoReaderBase.get_subhalos), [`get_main_subhalo`](@extref CosmoReaderBase.get_main_subhalo),
`get_halo`, and [`get_parent_subhalo`](@extref CosmoReaderBase.get_parent_subhalo) go
from halos to subhalos and back. The main subhalo of a halo never has a parent here, although the field `SubhaloParent`
gives it one in a few halos.


## Merger trees

```jldoctest guide
julia> subhalo = Subhalo(snapshot, 0);

julia> progenitor = first_progenitor(subhalo)
Subhalo 0 at z = 1.0 in Box

julia> descendant(progenitor) == subhalo
true

julia> branch = main_branch(get_tree_node(subhalo));

julia> read_prop(branch, :vmax)
2-element Vector{Float32}:
 200.0
 200.0
```
You can follow a tree with subhalos or with the nodes that `get_tree_node` returns. Nodes are faster when you read
properties, because these come from the merger tree and not from the group catalog of every snapshot. The
[Quick Start](@extref CosmoReaderBase Working-with-Merger-Trees) of CosmoReaderBase introduces all functions for merger
trees.

Some subhalos, mostly small ones, are not in the merger tree. Functions like `get_tree_node` and `first_progenitor` throw
an error for them, so check with `has_tree_node` when you go through many subhalos:
```julia
for id in 0:999
    subhalo = Subhalo(snapshot, id)
    has_tree_node(subhalo) || continue
    masses = read_prop(main_branch(get_tree_node(subhalo)), :smst)[:stars, :]
    # ...
end
```

There are up to three merger trees, which you choose with the keyword argument `type`, e.g.,
`first_progenitor(subhalo; type=:lhalotree)`:
- `:sublink` (the default) follows the dark matter of the subhalos.
- `:sublink_gal` follows their stars and star-forming gas. It has no subhalos without these, and its files are not part
  of the public data release.
- `:lhalotree` is the tree of LHaloTree.

A name that subhalos and halos share, like `:pos`, is the property of the subhalo in a tree. Use the name of the field for
the one of the halo, e.g., `:GroupPos`.
SubLink also has the mass of the particles that it follows, `:tree_mass`, and the sum of these masses along the main
branch, `:MassHistory`.

### Reading many nodes

To go through all mergers of a massive subhalo, read its whole tree at once with
[`read_tree`](@extref `MergerTreeInterface.read_tree-Tuple{CosmoReaderBase.AbstractHalo, Any}`):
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
The result has the last descendant of the subhalo and all progenitors of that. Request all the properties that you need
in the same call.

The other subhalos of the same halo are not included. Get them with
[`halos_in_fof(get_tree_node(subhalo))`](@extref MergerTreeInterface.halos_in_fof). SubLink sorts them by decreasing
`:MassHistory`, so the first one is not always the main subhalo of the group catalog.


## Units

```julia
read_halos(snapshot, [:m200_crit])                    # physical units: M☉
read_halos(snapshot, [:m200_crit]; unitful=true)      # with the units attached
read_halos(snapshot, [:r200_crit]; units=:comoving)   # comoving kpc
read_halos(snapshot, [:r200_crit]; units=:sim)        # as in the files: comoving kpc/h
```
By default, masses are in M☉, lengths in physical kpc, and velocities in km/s, without factors of h. The units of all
properties are listed in [Properties](@ref). Velocities are peculiar velocities for particles, halos, and subhalos, so you
do not need the factors of √a or a from the [data specification](https://www.tng-project.org/data/docs/specifications/).

A few properties differ from the data specification or from what you may expect:
- `:BirthVel` is returned as in the files, in km/s. It is the peculiar velocity of a star at its formation times the
  scale factor at that time, so divide by that: `stars.BirthVel ./ stars.a_form'`.
- `:GFM_StellarFormationTime` is the scale factor at which a star formed, not a time.
- `:GFM_AGNRadiation` is the flux in erg/s/cm². The files have 4π times this value.
- The accretion rates of black holes are in M☉/yr. The conversion uses 0.97779 Gyr/h for the unit of time, which the
  data specification rounds to 0.978 Gyr/h.
- The energies injected by black holes are in M☉ (km/s)².
- Magnetic fields are in Gauss, and `:MagneticFieldDivergence` is in Gauss/kpc. The latter scales with h²/a³, whereas
  the data specification gives h³.
- `:BH_BPressure` is the magnetic pressure B²/8π around a black hole, in the same units as `:BH_Pressure`. It scales
  with h²/a⁴, like the square of `:MagneticField`. The scaling in the data specification does not agree with the
  magnetic fields of the gas in TNG50.
- `:TimeStep` is returned as in the files, since its units are not documented.

The size of the box, `boxlengths(sim)`, is in comoving kpc. Use `boxlengths(snapshot)` for the physical size at the
redshift of a snapshot.


## Properties

Each property has several names that you can use: the name of the field in the files, e.g., `:Coordinates`, a short name,
e.g., `:pos`, and in some cases further ones, such as the name in the output of Gadget, e.g., `:POS`.

The tables list the properties of the IllustrisTNG simulations. Not all snapshots have all of them.
[`has_prop(halo, prop)`](@extref `CosmoReaderBase.has_prop-Tuple{CosmoReaderBase.AbstractHalo, Symbol}`) checks a
property of a halo or subhalo. For the same tables in Julia, call
[`particle_properties(snapshot)`](@extref CosmoReaderBase.particle_properties),
[`halo_properties(snapshot)`](@extref CosmoReaderBase.halo_properties), or
[`subhalo_properties(snapshot)`](@extref CosmoReaderBase.subhalo_properties).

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

The particles of the original Illustris simulations also have `:NumTracers`, `:SmoothingLength`, `:Volume` (in kpc³),
`:BH_Mass_ini`, and `:BH_Mass_bubbles`. Their mass fractions of the elements have no row `:Ej`.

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

```julia
pc = IllustrisReader.default_particle_config()
# add a field that the default config does not have, without a unit
ConfigManager.add_property!(pc, "MyField", (nothing, nothing), :myfield)
# add another name for a field
ConfigManager.add_identifier!(pc, "GFM_Metallicity", :Z)

sim = IllustrisSimulation("path/to/TNG50-1"; particle_config=pc)
```
The config of a simulation holds the names and units of the particle, halo, and subhalo properties. The functions of
[`ConfigManager`](@extref CosmoReaderBase.ConfigManager) change it. The simulation gets a copy, so change `pc` before you
create the simulation. For an existing one, such as `TNG50(1)`, change
`CosmoReaderBase.get_config(sim).particle_config` directly.

The units of a field are a tuple `(factor, unit)`. `factor` converts the values in the files to comoving values in
`unit`. It is a function of the snapshot parameters `p`, which have the Hubble parameter `p.h0` and the redshift `p.z`,
or `nothing` if no conversion is needed. For lengths, e.g., the units are `(p -> 1 / p.h0, u"kpc")`. An optional argument
of [`add_property!`](@extref CosmoReaderBase.ConfigManager.add_property!) sets the exponent d of the scale factor in the
conversion from comoving to physical values, physical = comoving × a^d, which is 1 for lengths and -3 for densities.


## Memory

A simulation keeps some data in memory to avoid reading them again:

| Data                                                                     | At most                   |
|:-------------------------------------------------------------------------|:--------------------------|
| parts of the merger trees that were used last                            | 436 MB for each tree type |
| numbers and offsets of the particles, and tree positions, of halos       | 50 MB                     |
| list of snapshots, headers, and numbers of halos and particles per file  | usually a few MB          |

The limits apply to the whole simulation, however many halos and subhalos you use. Results of `read_particles`,
`read_halos`, and `read_tree` are not kept, and are freed once you no longer use them.

[`IllustrisReader.clear_cache!(sim)`](@ref clear_cache!) frees this memory, except for merger trees and their nodes that
you still have in variables. Also call it if the files change while Julia is running, e.g., when a download has finished,
and then get the trees and nodes again.
