# A value that is computed by the first task that needs it, while the other tasks that need it wait for it. If the
# computation throws, the value stays unset and is computed again the next time it is needed.
mutable struct Once{T}
    @atomic isset::Bool
    const lock::ReentrantLock
    value::T
    Once{T}() where {T} = new{T}(false, ReentrantLock())
end

@inline function _get!(compute, o::Once)
    (@atomic :acquire o.isset) && return o.value
    return _set!(compute, o)
end

@noinline function _set!(compute, o::Once)
    return @lock o.lock begin
        if !(@atomic :monotonic o.isset)
            o.value = compute()
            @atomic :release o.isset = true
        end
        o.value
    end
end

# The values of keys, each computed once. The dictionary is not changed once it is stored: a new key is added to a
# copy, which then replaces the dictionary. A key is therefore looked up without a lock, and the lock is held only
# to add a key, not while its value is computed, so that the values of different keys are computed in parallel.
mutable struct CacheDict{K,V}
    @atomic entries::Dict{K,Once{V}}
    const lock::ReentrantLock
end

CacheDict{K,V}() where {K,V} = CacheDict{K,V}(Dict{K,Once{V}}(), ReentrantLock())

# The value of `key`, which `compute()` returns if it is not cached yet.
@inline function _cached!(compute, c::CacheDict, key)
    o = get(@atomic(:acquire, c.entries), key, nothing)
    isnothing(o) && (o = _add_entry!(c, key))
    return _get!(compute, o)
end

@noinline function _add_entry!(c::CacheDict{K,V}, key) where {K,V}
    return @lock c.lock begin
        entries = @atomic :acquire c.entries
        o = get(entries, key, nothing)
        if isnothing(o)
            o = Once{V}()
            newentries = copy(entries)
            newentries[key] = o
            @atomic :release c.entries = newentries
        end
        o
    end
end

# The value of `key` if it is cached, or else `nothing`.
function _cached_value(c::CacheDict, key)
    o = get(@atomic(:acquire, c.entries), key, nothing)
    isnothing(o) && return nothing
    (@atomic :acquire o.isset) || return nothing
    return o.value
end

Base.isempty(c::CacheDict) = isempty(@atomic :acquire c.entries)

Base.empty!(c::CacheDict{K,V}) where {K,V} = (@lock c.lock @atomic :release c.entries = Dict{K,Once{V}}(); c)


# The parameters of a snapshot in the attributes of the group `Header`, which the particle files and the group catalogs
# both have.
struct SnapshotParams
    boxsize::Float64
    h0::Float64
    omega_0::Float64
    omega_l::Float64
    z::Float64
    time::Float64
end

# The 0-based IDs of the first halo and subhalo in each file of the group catalog of a snapshot, followed by the total
# number.
struct CatalogStarts
    halos::Vector{Int}
    subhalos::Vector{Int}
end

# For each particle type, the 0-based index of the first particle in each file of a snapshot, followed by the total
# number, and the mass in the header if it is the same for all particles, or else 0.
struct ParticleInfo
    starts::Vector{Vector{Int}}
    masses::Vector{Float64}
end

# The objects of a simulation that are read once and kept in memory. Several tasks can use the cache at the same time:
# each object is read by the first task that needs it, and objects of different keys are read in parallel. A cache
# belongs to the directory `dir` of the first simulation that uses it.
mutable struct IllustrisCache
    dir::Union{Nothing,String}
    const dirlock::ReentrantLock
    const snapshotids::CacheDict{Nothing,Vector{Int}}
    const snapshots::CacheDict{Int,Any}
    const params::CacheDict{Int,SnapshotParams}
    const catalogs::CacheDict{Int,CatalogStarts}
    const particles::CacheDict{Int,ParticleInfo}
    const emptyfields::CacheDict{Tuple{Int,String,String},Any}
    # the merger trees by their type
    const trees::CacheDict{Symbol,Any}
end

IllustrisCache() = IllustrisCache(
    nothing,
    ReentrantLock(),
    CacheDict{Nothing,Vector{Int}}(),
    CacheDict{Int,Any}(),
    CacheDict{Int,SnapshotParams}(),
    CacheDict{Int,CatalogStarts}(),
    CacheDict{Int,ParticleInfo}(),
    CacheDict{Tuple{Int,String,String},Any}(),
    CacheDict{Symbol,Any}(),
)

Base.show(io::IO, ::IllustrisCache) = print(io, "IllustrisCache()")

function _clear!(cache::IllustrisCache)
    empty!(cache.snapshotids)
    empty!(cache.snapshots)
    empty!(cache.params)
    empty!(cache.catalogs)
    empty!(cache.particles)
    empty!(cache.emptyfields)
    empty!(cache.trees)
    return cache
end
