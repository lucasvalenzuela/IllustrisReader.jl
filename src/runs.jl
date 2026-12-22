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
function get_tng_dir()
    if haskey(ENV, "TNG_DIR")
        dir = ENV["TNG_DIR"]
        isdir(dir) || error("the environment variable TNG_DIR is $(repr(dir)), which is not a directory")
        return dir
    end
    dir = joinpath(homedir(), "sims.TNG")
    isdir(dir) || error(
        "the directory of the IllustrisTNG simulations, $dir, does not exist; set the environment variable TNG_DIR " *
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

function _get_run(box, nres, res, type, dir)
    res in 1:nres || throw(
        ArgumentError("the resolution level of $box has to be between 1 and $nres, but is $(repr(res))"),
    )
    type in (:bao, :dm, :dark) ||
        throw(ArgumentError("the type of the simulation has to be :bao or :dm, but is $(repr(type))"))
    name = string(box, "-", res, type === :bao ? "" : "-Dark")
    path = isnothing(dir) ? joinpath(get_tng_dir(), name) : dir
    # the same directory gives the same simulation, however it is written; creating the simulation throws if there is none
    rundir = isdir(path) ? realpath(path) : abspath(path)
    return _cached!(() -> IllustrisSimulation(rundir; name), _RUNS, (name, rundir))
end

for (box, nres) in ((:TNG50, 4), (:TNG100, 3), (:TNG300, 3))
    boxname = string(box)
    @eval begin
        """
            $($boxname)(res=1, type=:bao; dir=nothing) -> IllustrisSimulation

        Returns the simulation $($boxname) of [IllustrisTNG](https://www.tng-project.org).

        The simulation is created once for each directory and kept until [`IllustrisReader.clear_runs!`](@ref) is
        called.

        # Arguments
        - `res`: the resolution level between 1, the highest resolution, and $($nres)
        - `type`: `:bao` for the run with baryons, or `:dm` (or `:dark`) for the dark-matter-only run

        # Keyword arguments
        - `dir=nothing`: the directory of the simulation, which holds the directory `output`. By default, it is the
          directory with the name of the simulation, e.g., `$($boxname)-1-Dark`, in
          [`IllustrisReader.get_tng_dir`](@ref).

        # Examples
        ```jldoctest
        julia> $($boxname)(1, :dm; dir)
        Simulation: $($boxname)-1-Dark
        ```
        """
        $box(res=1, type=:bao; dir=nothing) = _get_run($boxname, $nres, res, type, dir)
    end
end
