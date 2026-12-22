"""
    IllustrisReader.get_tng_dir()

Returns the directory that holds the directories of the IllustrisTNG simulations, such as `TNG50-1`: `ENV["TNG_DIR"]` if
it is set, which has to be an existing directory, and otherwise `sims.TNG` in the home directory.

# Examples
```jldoctest
julia> withenv("TNG_DIR" => "/path/to/nowhere") do
           IllustrisReader.get_tng_dir()
       end
ERROR: the environment variable TNG_DIR is "/path/to/nowhere", which is not a directory
```
"""
get_tng_dir() = _runs_dir("TNG_DIR", "sims.TNG", "IllustrisTNG")

"""
    IllustrisReader.get_illustris_dir()

Returns the directory that holds the directories of the original Illustris simulations, such as `Illustris-1`:
`ENV["ILLUSTRIS_DIR"]` if it is set, which has to be an existing directory, and otherwise `sims.illustris` in the home
directory.

# Examples
```jldoctest
julia> withenv("ILLUSTRIS_DIR" => "/path/to/nowhere") do
           IllustrisReader.get_illustris_dir()
       end
ERROR: the environment variable ILLUSTRIS_DIR is "/path/to/nowhere", which is not a directory
```
"""
get_illustris_dir() = _runs_dir("ILLUSTRIS_DIR", "sims.illustris", "Illustris")

function _runs_dir(variable, name, project)
    if haskey(ENV, variable)
        dir = ENV[variable]
        isdir(dir) || error("the environment variable $variable is $(repr(dir)), which is not a directory")
        return dir
    end
    dir = joinpath(homedir(), name)
    isdir(dir) || error(
        "the directory of the $project simulations, $dir, does not exist; set the environment variable $variable " *
        "to it, or pass the directory of the simulation as the keyword argument dir",
    )
    return dir
end

# The simulations of the run functions, by their name and directory.
const _RUNS = CacheDict{Tuple{String,String},IllustrisSimulation}()

"""
    IllustrisReader.clear_runs!()

Removes the simulations kept by [`TNG50`](@ref) and the other run functions, which then create new simulations when
called again.

# Examples
```jldoctest
julia> IllustrisReader.clear_runs!()
```
"""
clear_runs!() = (empty!(_RUNS); nothing)

# The name of the run of the simulation box with the resolution level and type.
function _run_name(box, nres, res, type)
    res in 1:nres || throw(
        ArgumentError("the resolution level of $box has to be between 1 and $nres, but is $(repr(res))"),
    )
    type in (:bao, :dm, :dark) ||
        throw(ArgumentError("the type of the simulation has to be :bao or :dm, but is $(repr(type))"))
    return string(box, "-", res, type === :bao ? "" : "-Dark")
end

# The simulation in `dir`, or by default in the directory with its name in the one that `get_runs_dir` returns.
function _get_run(get_runs_dir, name, kind, dir)
    path = isnothing(dir) ? joinpath(get_runs_dir(), name) : dir
    # the same directory gives the same simulation, however it is written; creating the simulation throws if there is none
    rundir = isdir(path) ? realpath(path) : abspath(path)
    return _cached!(() -> IllustrisSimulation(rundir; name, kind), _RUNS, (name, rundir))
end

for (box, nres, kind, runsdir, project) in (
    (:TNG50, 4, :tng, :get_tng_dir, "[IllustrisTNG](https://www.tng-project.org)"),
    (:TNG100, 3, :tng, :get_tng_dir, "[IllustrisTNG](https://www.tng-project.org)"),
    (:TNG300, 3, :tng, :get_tng_dir, "[IllustrisTNG](https://www.tng-project.org)"),
    (
        :Illustris,
        3,
        :illustris,
        :get_illustris_dir,
        "the original [Illustris](https://www.illustris-project.org) project",
    ),
)
    boxname = string(box)
    @eval begin
        """
            $($boxname)(res=1, type=:bao; dir=nothing) -> IllustrisSimulation

        Returns the simulation $($boxname) of $($project).

        The simulation is created once for each directory and kept until [`IllustrisReader.clear_runs!`](@ref) is
        called.

        # Arguments
        - `res`: the resolution level between 1, the highest resolution, and $($nres)
        - `type`: `:bao` for the run with baryons, or `:dm` (or `:dark`) for the dark-matter-only run

        # Keyword arguments
        - `dir=nothing`: the directory of the simulation, which holds the directory `output`. By default, it is the
          directory with the name of the simulation, e.g., `$($boxname)-1-Dark`, in
          [`IllustrisReader.$($(string(runsdir)))`](@ref).

        # Examples
        ```jldoctest
        julia> $($boxname)(1, :dm; dir)
        Simulation: $($boxname)-1-Dark
        ```
        """
        $box(res=1, type=:bao; dir=nothing) =
            _get_run($runsdir, _run_name($boxname, $nres, res, type), $(QuoteNode(kind)), dir)
    end
end

"""
    TNGCluster(; dir=nothing) -> IllustrisSimulation

Returns the simulation TNG-Cluster of [IllustrisTNG](https://www.tng-project.org), which consists of zoom-in simulations
of 352 galaxy clusters. Its particle types include the low-resolution dark matter `:bound1`.

The simulation is created once for each directory and kept until [`IllustrisReader.clear_runs!`](@ref) is called.

# Keyword arguments
- `dir=nothing`: the directory of the simulation, which holds the directory `output`. By default, it is the directory
  `TNG-Cluster` in [`IllustrisReader.get_tng_dir`](@ref).

# Examples
```jldoctest
julia> TNGCluster(; dir)
Simulation: TNG-Cluster
```
"""
TNGCluster(; dir=nothing) = _get_run(get_tng_dir, "TNG-Cluster", :zoom, dir)
