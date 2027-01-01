
const SEL = Union{Int64,Colon}  # Defined selector type

"""
    ReefState{F, PG, PS}

Mutable container holding the full ecological state of a simulated reef system
across time, space, and functional coral groups.

# Fields
- `wild_population::Array{Vector{F},3}` : Diameter samples (cm) for wild corals,
  indexed `[timestep, location, group]`. Each element is a `Vector` of individual
  colony diameters at that point in the simulation.
- `deployed_population::Array{Vector{F},3}` : Diameter samples (cm) for outplanted
  corals, with the same `[timestep, location, group]` indexing.
- `deployment_times::Array{F,3}` : Number of corals deployed at each
  `[timestep, location, group]` combination.
- `growth_models::Vector{PG}` : Per-group growth functions. Each callable maps a
  colony diameter (cm) to its expected diameter at the next annual timestep.
- `survival_models::Vector{PS}` : Per-group survival functions. Each callable maps
  a colony diameter (cm) to an annual survival probability.
- `carrying_capacity::Vector{F}` : Maximum coral-bearing area in m^2 for each
  location. Limits total cover and constrains recruitment.
- `depths::Vector{F}` : Water depth in meters at each location. Used to compute
  depth-dependent bleaching mortality coefficients.
- `density::Vector{Int64}` : Maximum colony density in colonies per m^2 for each
  location. Recruitment is suppressed when the total population approaches this
  ceiling.

All other fields (DimArray tolerance and mortality stores, and fields prefixed
with `_`) are internal implementation details that may change between minor
versions.

# See Also
[`initialize_reef`](@ref), [`run_model!`](@ref)
"""
struct ReefState{
    F<:AbstractFloat,
    PG<:Function,
    PS<:Function
}
    wild_population::Array{Vector{F},3}  # [time, location] ⋅ group
    deployed_population::Array{Vector{F},3}  # [time, location] ⋅ group
    deployment_times::Array{F,3}  # [time, location] ⋅ group
    growth_models::Vector{PG}
    survival_models::Vector{PS}
    location_scalers::Array{F,3}
    density::Vector{Int64}  # Max population density per location
    depths::Vector{F}       # Depths of each location
    wild_dhw_tolerances::Array{F,4}
    deployed_dhw_tolerances::Array{F,4}
    mortalities::Array{F,4}
    carrying_capacity::Vector{F}  # Area that supports coral in m^2 for each location
    _max_pop_size::Int            # When to sample down population
    _pop_cache::Matrix{F}         # Temporary store of population
    _growth_cache::Matrix{F}      # Temporary store of population growth
    _location_cache::Vector{F}    # Temporary store of population for a given location
    _pop_buffer::Vector{F}        # Oversized buffer for updated population
    _location_buffer::Vector{F}   # Continually updated store of cover for all locations
    _recruit_buffer::Vector{F}    # Continually refreshed store of coral recruits
end

function Base.show(io::IO, ::MIME"text/plain", x::ReefState)
    return println(io, "TODO: Nice printing of ReefState")
end

"""
    Base.copy(rs::ReefState)

Create a thread-safe independent copy of `rs` for use in parallel model
evaluation (e.g. sensitivity analysis with `Threads.@threads`).

`deepcopy(rs)` is unsafe because `DimArray` is an immutable struct — Julia
returns the same instance rather than creating a new one with copied data.
Fields like `wild_dhw_tolerances` are therefore shared across copies and
corrupted by concurrent writes in `run_model!`.

This method avoids that by:
- Reconstructing each `DimArray` field explicitly with `copy(field.data)`,
  guaranteeing independent underlying arrays.
- Using `deepcopy` only for `wild_population` / `deployed_population`, whose
  elements are `Vector{F}` objects that must also be independent.
- Using `copy` (shallow) for plain numeric arrays — sufficient since no two
  threads operate on the same reef state instance.
- Sharing `growth_models` and `survival_models` — these hold immutable
  function objects and are safe to read concurrently.
"""
function Base.copy(rs::ReefState)
    return ReefState(
        deepcopy(rs.wild_population),
        deepcopy(rs.deployed_population),
        copy(rs.deployment_times),
        rs.growth_models,
        rs.survival_models,
        copy(rs.location_scalers),
        copy(rs.density),
        copy(rs.depths),
        copy(rs.wild_dhw_tolerances),
        copy(rs.deployed_dhw_tolerances),
        copy(rs.mortalities),
        copy(rs.carrying_capacity),
        rs._max_pop_size,
        copy(rs._pop_cache),
        copy(rs._growth_cache),
        copy(rs._location_cache),
        copy(rs._pop_buffer),
        copy(rs._location_buffer),
        copy(rs._recruit_buffer)
    )
end

function location_scalers_da(rs::ReefState)
    return DimArray(
        rs.location_scalers,
        (
            Dim{:scaler}([:growth, :mortality]),
            Dim{:location}(1:size(rs.location_scalers, 2)),
            Dim{:group}(1:size(rs.location_scalers, 3))
        )
    )
end

function wild_dhw_tolerances_da(rs::ReefState)
    n_ts, n_locs, n_groups, _ = size(rs.wild_dhw_tolerances)
    return DimArray(
        rs.wild_dhw_tolerances,
        (
            Dim{:timestep}(1:n_ts),
            Dim{:location}(1:n_locs),
            Dim{:group}(1:n_groups),
            Dim{:factor}([:mean, :stdev])
        )
    )
end

function deployed_dhw_tolerances_da(rs::ReefState)
    n_ts, n_locs, n_groups, _ = size(rs.deployed_dhw_tolerances)
    return DimArray(
        rs.deployed_dhw_tolerances,
        (
            Dim{:timestep}(1:n_ts),
            Dim{:location}(1:n_locs),
            Dim{:group}(1:n_groups),
            Dim{:factor}([:mean, :stdev])
        )
    )
end

function mortalities_da(rs::ReefState)
    n_ts, n_locs, n_groups, _ = size(rs.mortalities)
    return DimArray(
        rs.mortalities,
        (
            Dim{:timestep}(1:n_ts),
            Dim{:location}(1:n_locs),
            Dim{:group}(1:n_groups),
            Dim{:mortality}([:dhw, :cyclone])
        )
    )
end

@inline function n_timesteps(reef_state::ReefState)::Int64
    return size(reef_state.wild_population, 1)
end

@inline function n_locations(reef_state::ReefState)::Int64
    return size(reef_state.wild_population, 2)
end

@inline function n_groups(reef_state::ReefState)::Int64
    return size(reef_state.wild_population, 3)
end

"""
    total_wild(reef_state::ReefState, ts::Int64, loc::Int64)::Int64

Retrieve the total number of wold corals.
"""
@inline function total_wild(reef_state::ReefState, ts::SEL, loc::SEL)::Int64
    total = 0
    for grp in 1:n_groups(reef_state)
        total += length(reef_state.wild_population[ts, loc, grp])
    end

    return total
end
@inline function total_wild(reef_state::ReefState, ts::SEL, loc::SEL, grp::SEL)::Int64
    return @inbounds length(reef_state.wild_population[ts, loc, grp])
end

"""
    total_deployed(reef_state::ReefState, ts::Int64, loc::Int64)::Int64

Retrieve the total number of deployed corals.
"""
@inline function total_deployed(reef_state::ReefState, ts::Int64, loc::Int64)::Int64
    total = 0
    for grp in 1:n_groups(reef_state)
        total += total_deployed(reef_state, ts, loc, grp)
    end

    return total
end
@inline function total_deployed(reef_state::ReefState, ts::SEL, loc::SEL, grp::SEL)::Int64
    return @inbounds length(reef_state.deployed_population[ts, loc, grp])
end

function fill_population_buffer!(
    reef_state::ReefState,
    ts::Int64,
    loc::Int64,
    grp::Int64,
    recruits::Vector{Float32},
    pop_buffer::AbstractVector{Float32}
)::Nothing
    n_wild = total_wild(reef_state, ts, loc, grp)
    wild_pop = wild_population(reef_state, ts, loc, grp)
    @inbounds for j in 1:n_wild
        pop_buffer[j] = wild_pop[j]
    end

    n_deployed = total_deployed(reef_state, ts, loc, grp)
    if n_deployed > 0
        deployed_pop = deployed_population(reef_state, ts, loc, grp)
        @inbounds for j in 1:n_deployed
            pop_buffer[n_wild + j] = deployed_pop[j]
        end
    end

    n_recruits = length(recruits)
    if n_recruits > 0
        buf_cap = length(pop_buffer)
        avail = buf_cap - (n_wild + n_deployed)
        rec_n = min(n_recruits, avail)
        @inbounds for j in 1:rec_n
            pop_buffer[n_wild + n_deployed + j] = recruits[j]
        end
    end

    return nothing
end

"""
    fill_wild_population_buffer!(reef_state, ts, loc, grp, recruits, pop_buffer)

Like [`fill_population_buffer!`](@ref) but excludes the deployed population —
used where wild and deployed mortality are computed separately (each against
its own DHW tolerance stats) rather than as one merged pool.
"""
function fill_wild_population_buffer!(
    reef_state::ReefState,
    ts::Int64,
    loc::Int64,
    grp::Int64,
    recruits::Vector{Float32},
    pop_buffer::AbstractVector{Float32}
)::Nothing
    n_wild = total_wild(reef_state, ts, loc, grp)
    wild_pop = wild_population(reef_state, ts, loc, grp)
    @inbounds for j in 1:n_wild
        pop_buffer[j] = wild_pop[j]
    end

    n_recruits = length(recruits)
    if n_recruits > 0
        buf_cap = length(pop_buffer)
        avail = buf_cap - n_wild
        rec_n = min(n_recruits, avail)
        @inbounds for j in 1:rec_n
            pop_buffer[n_wild + j] = recruits[j]
        end
    end

    return nothing
end

"""
    wild_with_recruits(reef_state, ts, loc, grp, recruits, capacity)::Vector{Float32}

Build a fresh vector holding the positive wild diameters at `(ts, loc, grp)` followed by
the positive `recruits`, allocated at exact length. Recruits are truncated so that the
combined (pre-filter) count does not exceed `capacity`, matching the behaviour of
[`fill_wild_population_buffer!`](@ref) with a buffer of that length.
"""
function wild_with_recruits(
    reef_state::ReefState,
    ts::Int64,
    loc::Int64,
    grp::Int64,
    recruits::Vector{Float32},
    capacity::Int64
)::Vector{Float32}
    wild_pop = wild_population(reef_state, ts, loc, grp)
    n_wild = length(wild_pop)
    rec_n = min(length(recruits), max(capacity - n_wild, 0))

    result = Vector{Float32}(undef, n_wild + rec_n)
    k = 0
    @inbounds for j in 1:n_wild
        d = wild_pop[j]
        if d > 0.0f0
            k += 1
            result[k] = d
        end
    end
    @inbounds for j in 1:rec_n
        d = recruits[j]
        if d > 0.0f0
            k += 1
            result[k] = d
        end
    end
    resize!(result, k)

    return result
end

"""
    compact_positive!(v::Vector{Float32})::Vector{Float32}

Remove non-positive entries from `v` in place (preserving order) and return `v`.
"""
function compact_positive!(v::Vector{Float32})::Vector{Float32}
    k = 0
    @inbounds for j in eachindex(v)
        d = v[j]
        if d > 0.0f0
            k += 1
            v[k] = d
        end
    end
    resize!(v, k)

    return v
end

"""
    total_population(reef_state::ReefState, ts::Int64, loc::Int64)::Int64

Retrieve the total population count.
"""
@inline function total_population(reef_state::ReefState, ts::Int64, loc::Int64)::Int64
    total = 0
    for grp in 1:n_groups(reef_state)
        total += length(reef_state.wild_population[ts, loc, grp])
        total += length(reef_state.deployed_population[ts, loc, grp])
    end

    return total
end
@inline function total_population(reef_state::ReefState, ts::SEL, loc::SEL, grp::SEL)::Int64
    wild = length(reef_state.wild_population[ts, loc, grp])
    deployed = length(reef_state.deployed_population[ts, loc, grp])
    return wild + deployed
end

@inline function wild_population(
    reef_state::ReefState, ts::SEL, loc::SEL, grp::SEL
)::Vector{Float32}
    return @inbounds reef_state.wild_population[ts, loc, grp]
end

@inline function deployed_population(
    reef_state::ReefState, ts::SEL, loc::SEL, grp::SEL
)::Vector{Float32}
    return @inbounds reef_state.deployed_population[ts, loc, grp]
end

@inline function coral_population(
    reef_state::ReefState, ts::SEL, loc::SEL, grp::SEL
)::Vector{Float32}
    n_wild = total_wild(reef_state, ts, loc, grp)
    n_deployed = total_deployed(reef_state, ts, loc, grp)
    result = Vector{Float32}(undef, n_wild + n_deployed)
    wild_pop = wild_population(reef_state, ts, loc, grp)
    @inbounds for j in 1:n_wild
        result[j] = wild_pop[j]
    end
    if n_deployed > 0
        deployed_pop = deployed_population(reef_state, ts, loc, grp)
        @inbounds for j in 1:n_deployed
            result[n_wild + j] = deployed_pop[j]
        end
    end
    return result
end
function coral_population!(
    reef_state::ReefState, ts::SEL, loc::SEL, grp::SEL, cache::AbstractVector
)::Vector{Float32}
    # TODO: Handle request for sets of groups or locations
    n_wild = total_wild(reef_state, ts, loc, grp)
    n_deployed = total_deployed(reef_state, ts, loc, grp)

    wild_pop = wild_population(reef_state, ts, loc, grp)
    @inbounds for j in 1:n_wild
        cache[j] = wild_pop[j]
    end

    if n_deployed > 0
        deployed_pop = deployed_population(reef_state, ts, loc, grp)
        @inbounds for j in 1:n_deployed
            cache[n_wild + j] = deployed_pop[j]
        end
    end

    return cache[1:(n_wild + n_deployed)]
end

function update_wild_sample!(
    reef_state::ReefState, ts::SEL, loc::SEL, group::SEL, pop::AbstractVector
)::Nothing
    @inbounds reef_state.wild_population[ts, loc, group] = pop

    return nothing
end

function update_deployed_sample!(
    reef_state::ReefState, ts::SEL, loc::SEL, group::SEL, pop::AbstractVector
)::Nothing
    @inbounds reef_state.deployed_population[ts, loc, group] = pop

    return nothing
end

function update_dhw_tol_mean!(
    reef_state::ReefState, ts::Int64, grp::Int64, vals::AbstractVector{Float32}
)::Nothing
    @inbounds reef_state.wild_dhw_tolerances[ts, :, grp, 1] = vals

    return nothing
end
function update_dhw_tol_mean!(
    reef_state::ReefState, ts::Int64, loc::Int64, grp::Int64, val::Float32
)::Nothing
    @inbounds reef_state.wild_dhw_tolerances[ts, loc, grp, 1] = val

    return nothing
end

function update_dhw_tol_std!(
    reef_state::ReefState, ts::Int64, loc::Int64, grp::Int64, val::Float32
)::Nothing
    @inbounds reef_state.wild_dhw_tolerances[ts, loc, grp, 2] = val

    return nothing
end

"""
    initialize_reef(;
        n_timesteps::Int=75,
        n_locs::Int=100,
        group_names=Kora.TARGET_GROUPS,
        density::Union{Int64,Vector{Int64}}=20,
        area=90.0,
        depths::Union{Float64,Vector{Float64}}=9.0,
        growth_models::AbstractCoralBehavior=Kora.growth_models,
        survival_models::AbstractCoralBehavior=Kora.survival_models
    )::ReefState

Allocate and return a `ReefState` sized for `n_locs` reef locations and
`n_timesteps` annual time steps.

All population arrays are initialised empty. Call `initialize_coral_population!`
to seed the starting population before running a simulation.

# Arguments
- `n_timesteps` : Number of annual time steps to allocate (default: `75`).
- `n_locs` : Number of reef locations (default: `100`).
- `group_names` : Labels for the functional coral groups. Must match the groups
  used to fit `growth_models` and `survival_models`
  (default: `Kora.TARGET_GROUPS`, the five groups used by the bundled models).
- `density` : Maximum colony density in colonies per m^2. Provide a scalar to
  apply the same ceiling to every location, or a per-location `Vector{Int64}`
  (default: `20`).
- `area` : Reef area available for coral cover in m^2. Provide a scalar or a
  per-location `Vector` (default: `90.0`).
- `depths` : Water depth in meters. Provide a scalar or a per-location
  `Vector{Float64}`. Depth controls bleaching mortality coefficients
  (default: `9.0`).
- `growth_models` : Fitted growth model collection, one function per functional
  group. Not loaded automatically; must be provided explicitly, e.g. via
  `load_models` on a bundled JSON asset.
- `survival_models` : Fitted survival model collection, one function per
  functional group. Not loaded automatically; must be provided explicitly, e.g.
  via `load_models` on a bundled JSON asset.

# Returns
`ReefState` : An empty reef state ready for population initialisation.

# Examples
```jldoctest
julia> using Kora

julia> gm = load_models(joinpath(pkgdir(Kora), "assets", "models",
           "offshore_north_growth_models.json"));

julia> sm = load_models(joinpath(pkgdir(Kora), "assets", "models",
           "offshore_north_survival_models.json"));

julia> rs = initialize_reef(; n_timesteps=10, n_locs=3,
           growth_models=gm, survival_models=sm);

julia> n_timesteps(rs), n_locations(rs)
(10, 3)
```

# See Also
[`initialize_coral_population!`](@ref), [`run_model!`](@ref),
[`load_models`](@ref)
"""
function initialize_reef(;
    n_timesteps=75,
    n_locs=100,
    group_names=Kora.TARGET_GROUPS,
    density::Union{Int64,Vector{Int64}}=20,  # Max density per unit area
    area=90.0,
    depths::Union{Float64,Vector{Float64}}=9.0,
    growth_models::AbstractCoralBehavior=Kora.growth_models,
    survival_models::AbstractCoralBehavior=Kora.survival_models
)::ReefState
    # The reef is sized for the model set actually passed in, which may have
    # fewer (or more) functional groups than the bundled five. Explicit
    # `group_names` must agree with the model count; otherwise adopt the model
    # set's own group names.
    n_models = length(growth_models.models)
    length(survival_models.models) == n_models || throw(
        ArgumentError(
            "growth model count ($(length(growth_models.models))) differs from " *
            "survival model count ($(length(survival_models.models)))"
        )
    )
    n_groups = length(group_names)
    if n_groups == length(Kora.TARGET_GROUPS)
        # Default group_names: adopt the model set's own names so a reduced
        # (or extended) model set sizes the reef consistently.
        if n_groups != n_models
            group_names = collect(growth_models.names)
            n_groups = n_models
        end
    elseif n_groups != n_models
        throw(
            ArgumentError(
                "group_names has $n_groups entries but the model sets have $n_models; " *
                "pass group_names matching the model count"
            )
        )
    end

    location_scalers = fill(1.0f0, 2, n_locs, n_groups)

    # Initialize empty vector arrays
    wild_population = Array{Vector{Float32},3}(undef, n_timesteps, n_locs, n_groups)
    deployed_population = Array{Vector{Float32},3}(undef, n_timesteps, n_locs, n_groups)

    # Each cell gets its own vector (avoid aliasing one shared empty vector)
    for i in eachindex(wild_population)
        wild_population[i] = Float32[]
        deployed_population[i] = Float32[]
    end
    deployment_times = zeros(Float32, n_timesteps, n_locs, n_groups)

    wild_dhw_tol = zeros(Float32, n_timesteps, n_locs, n_groups, 2)
    deployed_dhw_tol = zeros(Float32, n_timesteps, n_locs, n_groups, 2)
    mort = zeros(Float32, n_timesteps, n_locs, n_groups, 2)

    if !(depths isa Vector)
        depths = fill(depths, n_locs)
    end

    # _pop_cache::Matrix{F}        # Temporary store of population
    # _growth_cache::Matrix{F}     # Temporary store of population growth
    # _location_cache::Vector{F}   # Temporary store of population for a given location
    # _pop_buffer::Matrix{F}       # Continually updated store of cover for all locations
    # _location_buffer::Vector{F}  # Continually updated store of cover for all locations
    # _recruit_buffer::Vector{F}   # Continually refreshed store of coral recruits
    if area isa Real
        area = fill(Float32(area), n_locs)
    elseif !(area isa Vector{<:Real})
        throw(
            ArgumentError(
                "Area must be a single value or a vector indicating area of each location"
            )
        )
    end

    if density isa Integer
        density = fill(density, n_locs)
    elseif !(area isa Vector{<:Real})
        msg = "Density must be a single value or a vector indicating maximum population density of each location"
        throw(ArgumentError(msg))
    end

    buffer_size = Int64(maximum(area) * maximum(density) * 5)
    reef_state = ReefState(
        wild_population,
        deployed_population,
        deployment_times,
        growth_models.models,
        survival_models.models,
        location_scalers,
        density,
        Float32.(depths),
        wild_dhw_tol,
        deployed_dhw_tol,
        mort,
        area,
        10_000,
        zeros(Float32, n_locs, buffer_size),
        zeros(Float32, n_locs, buffer_size),
        zeros(Float32, n_locs),
        zeros(Float32, buffer_size),
        zeros(Float32, n_locs),
        zeros(Float32, n_locs)
    )

    return reef_state
end

"""
    reset!(reef_state::ReefState)

Clear out existing results with empty vector arrays, keeping only the initial state.
"""
function reset!(reef_state::ReefState)
    # Explicit loops: slice .= creates SubArray structs that WasmTarget's compile_new cannot handle
    n_ts = size(reef_state.wild_population, 1)
    n_locs = size(reef_state.wild_population, 2)
    n_grps = size(reef_state.wild_population, 3)
    @inbounds for ts in 2:n_ts, loc in 1:n_locs, grp in 1:n_grps
        reef_state.wild_population[ts, loc, grp] = Float32[]
        reef_state.deployed_population[ts, loc, grp] = Float32[]
    end

    n_ts2 = size(reef_state.wild_dhw_tolerances, 1)
    n_locs2 = size(reef_state.wild_dhw_tolerances, 2)
    n_grps2 = size(reef_state.wild_dhw_tolerances, 3)
    @inbounds for ts in 2:n_ts2, loc in 1:n_locs2, grp in 1:n_grps2
        reef_state.wild_dhw_tolerances[ts, loc, grp, 1] = 0.0f0
        reef_state.deployed_dhw_tolerances[ts, loc, grp, 1] = 0.0f0
    end
    return reef_state
end

# Initial colony diameters of the five bundled functional groups, as truncated
# log-normal parameters (μ, σ) in cm.
const _bundled_size_distribution = (
    (2.2382145f0, 0.74870664f0),  # Tabular Acropora
    (2.1610258f0, 0.64033926f0),  # Corymbose Acropora
    (1.7919482f0, 0.62202924f0),  # branching non-Acropora
    (2.0454452f0, 1.4701339f0),   # Small massives and encrusting
    (1.9826132f0, 1.4488107f0)    # Large massives
)

# Default (μ, σ) of the truncated log-normal initial size distribution (cm) for
# functional groups beyond the five bundled ones: the massive-coral parameters.
const _default_size_distribution = (1.9826132f0, 1.4488107f0)

# Bundled parameters laid out as a concrete Matrix{Float32} so that
# WasmTarget-compiled code (and all callers) can index a fully concrete
# array type: `size_dist[grp, 1]`, `size_dist[grp, 2]`.
const _BUNDLED_SIZE_DIST_MATRIX = let
    m = Matrix{Float32}(undef, 5, 2)
    for g in 1:5
        m[g, 1], m[g, 2] = _bundled_size_distribution[g]
    end
    m
end

"""
    size_distribution(n_groups=length(_bundled_size_distribution))::Matrix{Float32}

Per-functional-group truncated log-normal parameters `(μ, σ)` (cm) used to seed
initial colony diameters. Returns an `n_groups × 2` matrix whose row `g` is
group `g`'s `(μ, σ)`.

For reef systems with more functional groups than the bundled five, groups beyond
the fifth use `_default_size_distribution`.

Always returns a concrete `Matrix{Float32}` — a single concrete type that is
trim-safe for WasmTarget, unlike runtime-length tuples.
"""
function size_distribution(n_groups=length(_bundled_size_distribution))
    n_groups <= length(_bundled_size_distribution) &&
        return _BUNDLED_SIZE_DIST_MATRIX[1:n_groups, :]
    n_bundled = length(_bundled_size_distribution)
    m = Matrix{Float32}(undef, n_groups, 2)
    for g in 1:n_groups
        μ, σ = g <= n_bundled ? _bundled_size_distribution[g] : _default_size_distribution
        m[g, 1], m[g, 2] = μ, σ
    end
    return m
end

# Wrap a Vector of (μ, σ) pairs into an n_groups × 2 Matrix{Float32}.
function _sd_matrix_from_pairs(pairs::Vector, n_groups::Int64)::Matrix{Float32}
    m = Matrix{Float32}(undef, n_groups, 2)
    for g in 1:n_groups
        m[g, 1], m[g, 2] = Float32(pairs[g][1]), Float32(pairs[g][2])
    end
    return m
end

function _sample_lognormal_bounded(
    μ::Float32, σ::Float32, lo::Float64, hi::Float64, n::Int64, rng::AbstractRNG
)::Vector{Float32}
    out = Vector{Float32}(undef, n)
    for i in 1:n
        x = exp(Float64(μ) + Float64(σ) * randn(rng))
        while x < lo || x > hi
            x = exp(Float64(μ) + Float64(σ) * randn(rng))
        end
        out[i] = Float32(x)
    end
    return out
end

const _DETERMINISTIC_INIT_PERM_SEED = 20250101

"""
    _quantile_lognormal_bounded(μ, σ, hi, n, grp)::Vector{Float32}

Deterministic counterpart of `_sample_lognormal_bounded(μ, σ, 0.0, hi, n, rng)`.
Colony `i` of `n` is placed at probability `p_i = (i - 0.5) / n` of the log-normal
truncated to `(0, hi]`, i.e. `exp(μ + σ Φ⁻¹(p_i Φ((ln hi - μ) / σ)))`, capped at `hi`
and stored as `Float32`.

The quantiles are returned in a **fixed** permutation, `randperm(Xoshiro(20250101 + grp), n)`,
which does not depend on the run `rng`. Downstream code indexes per-colony random draws by
array position, so ascending quantiles would tie size to position (and hence to those
draws); a fixed shuffle removes that coupling while keeping every run identical. The run
`rng` is not consumed.
"""
function _quantile_lognormal_bounded(
    μ::Float32, σ::Float32, hi::Float64, n::Int64, grp::Int
)::Vector{Float32}
    out = Vector{Float32}(undef, n)
    n == 0 && return out
    phi_hi = StatsFuns.normcdf((log(hi) - Float64(μ)) / Float64(σ))
    for i in 1:n
        p = (i - 0.5) / n
        x = exp(Float64(μ) + Float64(σ) * StatsFuns.norminvcdf(p * phi_hi))
        out[i] = Float32(min(x, hi))
    end
    return out[randperm(Xoshiro(_DETERMINISTIC_INIT_PERM_SEED + grp), n)]
end

"""
    initialize_coral_population!(
        reef_state::ReefState,
        loc::Int64,
        target_pop_size::Int64;
        group_proportions::Vector{Float32}=[0.1f0, 0.2f0, 0.25f0, 0.2f0, 0.25f0],
        deterministic::Bool=false,
        rng::AbstractRNG=Random.GLOBAL_RNG
    )::Nothing

    initialize_coral_population!(
        reef_state::ReefState;
        deterministic::Bool=false,
        rng::AbstractRNG=Random.GLOBAL_RNG
    )

Seed the initial coral population at timestep 1 with colony diameter samples
drawn from per-group log-normal size distributions.

The no-location convenience method seeds all locations using a target population
size derived from the maximum carrying capacity in `reef_state`. Colony sizes are
drawn from group-specific truncated log-normal distributions and written as
diameter vectors (cm) into `wild_population[1, loc, grp]`.

# Arguments
- `reef_state` : The `ReefState` to populate. Population data are written
  in-place at timestep 1.
- `loc` : Index of the location to seed (1-based).
- `target_pop_size` : Total number of colonies to place at this location. Actual
  per-group counts are `round(target_pop_size * group_proportions[grp])`.
- `group_proportions` : Proportion of the total population assigned to each
  functional group. Must sum to 1.0 (checked with `atol=1e-6`).
  Default: equal proportions (`1 / n_groups(reef_state)` each).
- `size_dist` : Per-group truncated log-normal initial size parameters
  `(μ, σ)` in cm (default: `size_distribution()`, which covers the bundled five
  and defaults further groups to the massive-coral parameters).
- `deterministic` : If `false` (default), diameters are random draws from the truncated
  log-normal. If `true`, colony `i` of `N` in a group is instead set to the
  `(i - 0.5) / N` quantile of the same truncated log-normal, so the initial size
  distribution (and therefore initial cover) is identical on every call and does not
  depend on `rng`. The quantiles are stored in a fixed permutation
  (`randperm(Xoshiro(20250101 + group), N)`) rather than in ascending order, because
  per-colony random draws later in the model are indexed by array position.
  Only the log-normal methods support this; the size-class (`size_class_weight`)
  method draws uniformly within bins and is unchanged.
- `rng` : Random number generator for reproducible diameter draws
  (default: `Random.GLOBAL_RNG`). Not used for diameters when `deterministic=true`.

# Returns
`Nothing`

# See Also
[`initialize_reef`](@ref), [`run_model!`](@ref)
"""
function initialize_coral_population!(
    reef_state::ReefState,
    loc::Int64,
    target_pop_size::Int64;
    group_proportions::Union{Vector{Float32},Nothing}=nothing,
    size_dist=nothing,
    init_dhw_tol_mean=nothing,
    init_dhw_tol_std=nothing,
    deterministic::Bool=false,
    rng::AbstractRNG=Random.GLOBAL_RNG
)::Nothing
    n_grps = n_groups(reef_state)
    # Resolve defaults from the reef's group count: the bundled five keep their
    # fitted values exactly; any other number of groups gets equal proportions,
    # the massive-coral size distribution and the conservative founder spread.
    if group_proportions === nothing
        group_proportions = fill(1.0f0 / n_grps, n_grps)
    end
    # size_distribution returns a concrete Matrix{Float32} (trim-safe for
    # WasmTarget); Vector-of-pairs overrides are wrapped into the same form.
    size_dist = if size_dist === nothing
        size_distribution(n_grps)
    elseif size_dist isa Vector
        _sd_matrix_from_pairs(size_dist, n_grps)
    else
        size_dist
    end
    # Element-at-a-time loop (no runtime splatting of a tuple into a Vector
    # literal): the bundled means are reused for the first n_groups entries,
    # with the conservative founder spread beyond the fifth group.
    if init_dhw_tol_mean === nothing
        init_dhw_tol_mean = Vector{Float32}(undef, n_grps)
        for g in 1:n_grps
            init_dhw_tol_mean[g] = g <= length(_bundled_init_dhw_tol_mean) ?
                _bundled_init_dhw_tol_mean[g] : _bundled_init_dhw_tol_mean[end]
        end
    end
    init_dhw_tol_std =
        init_dhw_tol_std === nothing ? founder_dhw_tolerance_std(n_grps) : init_dhw_tol_std

    # Verify proportions sum to 1
    if !isapprox(sum(group_proportions), 1.0f0; atol=1e-6)
        throw(ArgumentError("Group proportions must sum to 1.0"))
    end

    edges = bin_edges(n_grps)
    for grp in 1:n_grps
        n_samples = round(Int, target_pop_size * group_proportions[grp])
        μ_g, σ_g = size_dist[grp, 1], size_dist[grp, 2]
        hi = Float64(maximum(edges[grp, :]))
        initial_population = if deterministic
            _quantile_lognormal_bounded(μ_g, σ_g, hi, Int64(n_samples), grp)
        else
            _sample_lognormal_bounded(μ_g, σ_g, 0.0, hi, n_samples, rng)
        end

        update_wild_sample!(reef_state, 1, loc, grp, initial_population)
    end

    # Explicit loops: view() constructs SubArray structs that hit the same compile_new
    # BoundsError in WasmTarget as broadcast .= — scalar indexing avoids all intermediate structs
    n_locs = size(reef_state.wild_dhw_tolerances, 2)

    # Only ts=1 is seeded here — like the mean, the standard deviation is a
    # per-timestep quantity that the simulation loop carries forward (and
    # narrows/widens) itself; pre-filling every ts would just be stale data
    # masquerading as state.
    for loc in 1:n_locs, grp in 1:n_grps
        reef_state.wild_dhw_tolerances[1, loc, grp, 1] = init_dhw_tol_mean[grp]
    end

    for loc in 1:n_locs, grp in 1:n_grps
        reef_state.wild_dhw_tolerances[1, loc, grp, 2] = init_dhw_tol_std[grp]
    end

    return nothing
end
function initialize_coral_population!(
    reef_state::ReefState;
    deterministic::Bool=false,
    rng::AbstractRNG=Random.GLOBAL_RNG
)::Nothing
    n_locs = n_locations(reef_state)
    sample_size = ceil(Int64, maximum(reef_state.carrying_capacity) * 5)
    for loc in 1:n_locs
        initialize_coral_population!(
            reef_state, loc, sample_size; deterministic=deterministic, rng=rng
        )
    end
end

"""
    _default_size_class_weight()::Matrix{Float32}

Default Part 5 v2 per-(group, size-class) composition weights: group `g`'s
row is that group's truncated-log-normal per-bin probability mass (see
`size_distribution()` / `bin_edges()`), renormalized over just the 7
`bin_widths()` bins (which exclude the `[0, bin_edges()[g, 1]]` span) and
scaled by 0.2 -- the same equal-group default `initialize_coral_population!`
uses. Used as the fallback when `initialize_coral_population!`'s
`size_class_weight` argument sums to zero, so clearing it reproduces
today's per-group log-normal output.
"""
# Initial DHW tolerance means for the five bundled functional groups.
const _bundled_init_dhw_tol_mean = (
    3.751612251f0, 4.081622683f0, 4.487465256f0, 6.165751937f0, 7.153507902f0
)

function _default_size_class_weight(n_groups=5)::Matrix{Float32}
    dists = size_distribution(n_groups)
    edges = bin_edges(n_groups)
    n_bins = size(edges, 2) - 1
    w = Matrix{Float32}(undef, n_groups, n_bins)
    for grp in 1:n_groups
        μ, σ = Float64(dists[grp, 1]), Float64(dists[grp, 2])
        bmax = Float64(maximum(edges[grp, :]))
        f_bmax = _lognormal_cdf(bmax, μ, σ)
        row = Vector{Float64}(undef, n_bins)
        for b in 1:n_bins
            lo, hi = Float64(edges[grp, b]), Float64(edges[grp, b + 1])
            row[b] = (_lognormal_cdf(hi, μ, σ) - _lognormal_cdf(lo, μ, σ)) / f_bmax
        end
        row ./= sum(row)
        w[grp, :] .= Float32.(row) .* 0.2f0
    end
    return w
end

function _lognormal_cdf(x::Float64, μ::Float64, σ::Float64)::Float64
    x <= 0.0 && return 0.0
    z = (log(x) - μ) / (σ * sqrt(2.0))
    return 0.5 * (1.0 + rational_erf(z))
end

function _sample_uniform(lo::Float64, hi::Float64, n::Int64, rng::AbstractRNG)::Vector{Float32}
    return Float32.(lo .+ (hi - lo) .* rand(rng, n))
end

"""
    initialize_coral_population!(
        reef_state::ReefState,
        loc::Int64,
        target_pop_size::Int64,
        size_class_weight::Matrix{Float32};
        rng::AbstractRNG=Random.GLOBAL_RNG
    )::Nothing

Seed the initial coral population like the group-proportion method, but
distribute colonies across specific (functional group, diameter size-class)
cells instead of drawing each group from its full log-normal shape.

# Arguments
- `size_class_weight` : `(n_groups, 7)` matrix of relative weights over
  (functional group, diameter bin) -- bin `b` spans
  `bin_edges()[grp, b] .. bin_edges()[grp, b + 1]` (`bin_widths()`'s 7 bins
  per group). Need not sum to 1; normalized internally over all cells.
  A zero (or non-finite) sum falls back to `_default_size_class_weight()`.
  Colony count per cell = `round(target_pop_size * normalized_weight)`;
  diameters for that cell are drawn **uniformly** within its bin's edges --
  unlike the per-group method, there is no log-normal shape left to
  preserve once the user has specified the within-group distribution
  directly via the grid.

# See Also
[`initialize_coral_population!`](@ref) (per-group log-normal variant)
"""
function initialize_coral_population!(
    reef_state::ReefState,
    loc::Int64,
    target_pop_size::Int64,
    size_class_weight::Matrix{Float32};
    init_dhw_tol_mean=nothing,
    init_dhw_tol_std=nothing,
    rng::AbstractRNG=Random.GLOBAL_RNG
)::Nothing
    n_grps = n_groups(reef_state)
    # Same reef-derived defaults as the per-group method above (element-at-a-time
    # loop, no runtime splatting, for WasmTarget trim-safety).
    if init_dhw_tol_mean === nothing
        init_dhw_tol_mean = Vector{Float32}(undef, n_grps)
        for g in 1:n_grps
            init_dhw_tol_mean[g] = g <= length(_bundled_init_dhw_tol_mean) ?
                _bundled_init_dhw_tol_mean[g] : _bundled_init_dhw_tol_mean[end]
        end
    end
    init_dhw_tol_std =
        init_dhw_tol_std === nothing ? founder_dhw_tolerance_std(n_grps) : init_dhw_tol_std

    edges = bin_edges(n_grps)
    n_bins = size(edges, 2) - 1
    size(size_class_weight) == (n_grps, n_bins) || throw(ArgumentError(
        "size_class_weight must be $n_grps×$n_bins (groups × diameter bins), " *
        "got $(size(size_class_weight))"
    ))

    total_w = sum(size_class_weight)
    w = (total_w > 0 && isfinite(total_w)) ? size_class_weight : _default_size_class_weight(n_grps)
    total_w = sum(w)

    for grp in 1:n_grps
        diams = Float32[]
        for b in 1:n_bins
            n_cells = round(Int64, target_pop_size * (w[grp, b] / total_w))
            n_cells <= 0 && continue
            lo, hi = Float64(edges[grp, b]), Float64(edges[grp, b + 1])
            append!(diams, _sample_uniform(lo, hi, n_cells, rng))
        end
        update_wild_sample!(reef_state, 1, loc, grp, diams)
    end

    # Explicit loops -- see the per-group method above for why (WasmTarget
    # BoundsError avoidance); not relevant here but kept consistent.
    n_locs = size(reef_state.wild_dhw_tolerances, 2)
    for loc2 in 1:n_locs, grp in 1:n_grps
        reef_state.wild_dhw_tolerances[1, loc2, grp, 1] = init_dhw_tol_mean[grp]
    end
    for loc2 in 1:n_locs, grp in 1:n_grps
        reef_state.wild_dhw_tolerances[1, loc2, grp, 2] = init_dhw_tol_std[grp]
    end

    return nothing
end

"""
    deploy_corals!(reef_state, ts, loc, n, grp; rng=Random.GLOBAL_RNG)

Seed `n` outplanted coral colonies of functional group `grp` at location `loc`
and timestep `ts`.

Colony initial diameters are sampled from the truncated log-normal size distribution
for `grp` (bounded by the group's diameter bin edges) and stored in
`reef_state.deployed_population[ts, loc, grp]`. Any existing deployed population
at that slot is overwritten.

This function is called internally when coral deployment is active in `run_model!`.
Direct calls are supported for testing but are not part of the standard simulation
workflow -- use the deployment configuration in `run_model!` to trigger outplanting
within a simulation run.

# Arguments
- `reef_state` : `ReefState` to update in-place.
- `ts` : Timestep index at which deployment occurs (1-based).
- `loc` : Location index at which corals are deployed (1-based).
- `n` : Number of colonies to deploy.
- `grp` : Functional group index (1-based).
- `rng` : Random number generator for reproducible diameter draws
  (default: `Random.GLOBAL_RNG`).

# Returns
`Nothing`

# See Also
[`initialize_coral_population!`](@ref), [`run_model!`](@ref)
"""
function deploy_corals!(reef_state, ts, loc, n, grp; rng=Random.GLOBAL_RNG)::Nothing
    n_grps = n_groups(reef_state)
    sd = size_distribution(n_grps)
    μ_g, σ_g = sd[grp, 1], sd[grp, 2]
    edges = bin_edges(n_grps)[grp, :]

    deploy_sample = _sample_lognormal_bounded(
        μ_g, σ_g, 0.0, Float64(maximum(edges)), n, rng
    )

    return update_deployed_sample!(reef_state, ts, loc, grp, deploy_sample)
end

function update_pop_cache!(reef_state, current_diams, loc)::Nothing
    n_diams = length(current_diams)
    @inbounds for j in 1:n_diams
        reef_state._pop_cache[loc, j] = current_diams[j]
    end
    n = size(reef_state._pop_cache, 2)
    @inbounds for j in (n_diams + 1):n
        reef_state._pop_cache[loc, j] = 0.0f0
    end
    return nothing
end

"""
    resample_wild_population!(
        reef_state::ReefState,
        ts::Int64,
        loc::Int64,
        grp::Int64,
        diams::AbstractArray{Float32},
        class_diams::Matrix{Float32};
        rng::AbstractRNG=Random.GLOBAL_RNG
    )::Nothing

Sample from population to avoid exceeding density threshold (coral per m²).
"""
function resample_wild_population!(
    reef_state::ReefState,
    ts::Int64,
    loc::Int64,
    grp::Int64,
    diams::AbstractArray{Float32},
    class_diams::Matrix{Float32};
    rng::AbstractRNG=Random.GLOBAL_RNG
)::Nothing
    next_pop = @view(reef_state._pop_cache[loc, :])
    max_sample_size =
        Int64(reef_state.carrying_capacity[loc] * reef_state.density[loc]) * 20

    # If population is below max sample size, keep everything
    if length(diams) <= max_sample_size
        update_pop_cache!(reef_state, diams)
    else
        # Resample only when population exceeds max sample size
        # Use size-stratified sampling to maintain size distribution
        size_weights = zeros(Float32, length(diams))
        for (sz_end, sz_start) in eachrow(class_diams)
            in_class = sz_start .< diams .<= sz_end
            if any(in_class)
                # Weight by colony size to maintain proper cover representation
                size_weights[in_class] .= diams[in_class] ./ sum(diams[in_class])
            end
        end

        # Sample proportionally to maintain size structure
        sampled_idx = sample(
            rng, 1:length(diams), Weights(size_weights), max_sample_size; replace=false
        )
        next_pop .= diams[sampled_idx]
    end

    update_wild_sample!(reef_state, ts, loc, grp, next_pop[next_pop .> 0.0])

    return nothing
end

"""
    coral_cover(reef_state::ReefState)::Vector{Float32}
    coral_cover(reef_state::ReefState, ts::Int64)::Vector{Float32}
    coral_cover(reef_state::ReefState, ts::Int64, loc::Int64)::Float32
    coral_cover(diams::AbstractVector{<:AbstractFloat})

Compute total coral cover in m^2, summing over all wild and deployed colonies
across all functional groups.

The no-timestep form returns a `Vector` of summed cover across all locations for
each timestep. The single-timestep form returns a per-location `Vector` at `ts`.
The two-argument form returns a scalar for one timestep and one location. The
bare-vector form computes cover from a diameter vector (cm) directly, without
requiring a `ReefState`.

Colony area is computed as pi/4 * (d/100)^2 (m^2) for each diameter d in cm.

# Arguments
- `reef_state` : Source of population data.
- `ts` : Timestep index (1-based).
- `loc` : Location index (1-based).
- `diams` : Vector of colony diameters in cm.

# Returns
`Vector{Float32}` or `Float32` : Coral cover in m^2.

# See Also
[`group_cover`](@ref), [`juvenile_cover`](@ref), [`cover_cm_to_m2`](@ref)
"""
function coral_cover(reef_state::ReefState)::Vector{Float32}
    covers = zeros(Float32, n_timesteps(reef_state))
    for ts in axes(covers, 1)
        @inbounds covers[ts] = sum(coral_cover(reef_state, ts))
    end

    return covers
end
function coral_cover(reef_state::ReefState, ts::Int64)::Vector{Float32}
    loc_covers = reef_state._location_buffer
    for loc in eachindex(loc_covers)
        @inbounds loc_covers[loc] = coral_cover(reef_state, ts, loc)
    end

    return loc_covers
end
function coral_cover(reef_state::ReefState, ts::Int64, loc::Int64)::Float32
    total = 0.0f0
    @inbounds for grp in 1:n_groups(reef_state)
        total += sum(cover_cm_to_m2(reef_state.wild_population[ts, loc, grp]))
        total += sum(cover_cm_to_m2(reef_state.deployed_population[ts, loc, grp]))
    end

    return total
end
function coral_cover(diams::AbstractVector{<:AbstractFloat})
    return sum(cover_cm_to_m2.(diams))
end

"""
    group_cover(reef_state::ReefState)::Matrix{Float32}
    group_cover(reef_state::ReefState, ts::Int64)::Vector{Float32}

Compute mean coral cover in m^2 per functional group, averaged across all
locations.

The no-timestep form delegates to `group_cover_timeseries` and returns results
for every timestep as a matrix. The single-timestep form returns a per-group
vector at `ts`.

# Arguments
- `reef_state` : Source of population data.
- `ts` : Timestep index (1-based).

# Returns
`Matrix{Float32}` with shape `(n_timesteps, n_groups)`, or `Vector{Float32}`
with one element per functional group. Values are mean cover in m^2 across all
locations.

# See Also
[`coral_cover`](@ref), [`group_cover_timeseries`](@ref),
[`juvenile_cover`](@ref)
"""
function group_cover(reef_state::ReefState)::Matrix{Float32}
    return group_cover_timeseries(reef_state)
end

# Non-bootstrapped cover functions
function group_cover(reef_state::ReefState, ts::Int64)::Vector{Float32}
    n_grp = n_groups(reef_state)
    means = zeros(Float32, n_grp)

    for grp in 1:n_grp
        for loc in 1:n_locations(reef_state)
            pop = coral_population(reef_state, ts, loc, grp)
            means[grp] += sum(cover_cm_to_m2.(pop))
        end
        means[grp] /= n_locations(reef_state)
    end

    return means
end

"""
    group_cover_timeseries(reef_state::ReefState)::Matrix{Float32}

Compute mean coral cover in m^2 per functional group for every timestep,
averaged across all locations.

# Arguments
- `reef_state` : Source of population data.

# Returns
`Matrix{Float32}` : Cover matrix of shape `(n_timesteps, n_groups)`. Rows are
timesteps; columns are functional groups in the order defined by
`reef_state.wild_population`.

# See Also
[`group_cover`](@ref), [`coral_cover`](@ref)
"""
function group_cover_timeseries(reef_state::ReefState)::Matrix{Float32}
    n_ts = n_timesteps(reef_state)
    n_grp = n_groups(reef_state)
    covers = zeros(Float32, n_ts, n_grp)

    for ts in 1:n_ts
        covers[ts, :] = group_cover(reef_state, ts)
    end

    return covers
end

"""
    mature_coral_cover(reef_state::ReefState, ts::Int64)::Matrix{Float32}

Calculate the cover of sexually mature corals for each location and functional group.

Returns:
- Matrix{Float32} with dimensions (n_locations, n_groups) containing mature coral cover in m²
"""
function mature_coral_cover(reef_state::ReefState, ts::Int64)::Matrix{Float32}
    n_locs = n_locations(reef_state)
    n_grps = n_groups(reef_state)
    thresholds = mature_size_thresholds(n_grps)

    mature_cover = zeros(Float32, n_locs, n_grps)
    for grp in 1:n_grps, loc in 1:n_locs
        # Get population sample for this location/group
        pop = coral_population(reef_state, ts, loc, grp)

        # Sum cover of colonies above maturity threshold
        mature_cover[loc, grp] = cover_cm_to_m2(pop[pop .>= thresholds[grp]])
    end

    return mature_cover
end

"""
    recruit_cover(recruits::Array{Float32})::Vector{Float32}
    recruit_cover(recruits::Matrix{Vector{Float32}})::Vector{Float32}
    recruit_cover(ecostate::ReefState, recruits::Array{Float32})
    recruit_cover(ecostate::ReefState, recruits::Matrix{Vector{Float32}})

Compute total coral cover in m^2 for a cohort of new recruits, summed per location.

The single-argument forms allocate a fresh output vector. The two-argument forms
write into `ecostate._recruit_buffer` and return that view, avoiding allocation
inside the simulation loop.

Colony area is computed as `pi/4 * (d/100)^2` (m^2) for each recruit diameter `d`
in cm via [`cover_cm_to_m2`](@ref).

# Arguments
- `ecostate` : `ReefState` whose `_recruit_buffer` is used to store results.
- `recruits` : Per-location recruit diameter data. Either a 3-D `Array{Float32}`
  with axes `[location, group, colony]`, or a `Matrix{Vector{Float32}}` with
  dimensions `[location, group]`.

# Returns
`Vector{Float32}` : Total recruit cover in m^2, one element per location.

# See Also
[`coral_cover`](@ref), [`cover_cm_to_m2`](@ref)
"""
function recruit_cover(recruits::Array{Float32})::Vector{Float32}
    loc_cover = zeros(Float32, axes(recruits, 1))  # zeros for each location
    tmp_cover = cover_cm_to_m2.(recruits)
    @inbounds for i in eachindex(loc_cover)
        loc_cover[i] = sum(@view(tmp_cover[i, :, :]))
    end

    return loc_cover
end
function recruit_cover(recruits::Matrix{Vector{Float32}})::Vector{Float32}
    loc_cover = zeros(Float32, axes(recruits, 1))  # zeros for each location
    tmp_cover = cover_cm_to_m2.(recruits)
    @inbounds for i in eachindex(loc_cover)
        loc_cover[i] = sum(@view(tmp_cover[i, :, :]))
    end

    return loc_cover
end

function recruit_cover(ecostate::ReefState, recruits::Array{Float32})
    loc_cover = ecostate._recruit_buffer

    tmp_cover = cover_cm_to_m2.(recruits)
    @inbounds for i in eachindex(loc_cover)
        loc_cover[i] = sum(@view(tmp_cover[i, :, :]))
    end

    return loc_cover
end
function recruit_cover(ecostate::ReefState, recruits::Matrix{Vector{Float32}})
    loc_cover = ecostate._recruit_buffer

    tmp_cover = cover_cm_to_m2.(recruits)
    @inbounds for i in eachindex(loc_cover)
        loc_cover[i] = sum(@view(tmp_cover[i, :]))
    end

    return loc_cover
end

# Non-bootstrapped juvenile cover functions
"""
    juvenile_cover(
        reef_state::ReefState,
        ts::Int64;
        juvenile_threshold::Union{Nothing,Float32,Vector{Float32}}=nothing
    )::Vector{Float32}

Compute mean cover of sub-mature corals in m^2 per functional group at a single
timestep, averaged across all locations.

A colony is classified as juvenile when its diameter is strictly less than the
maturity threshold for its group. The default thresholds come from
`Kora.mature_size_thresholds()`; pass a custom value to override.

# Arguments
- `reef_state` : Source of population data.
- `ts` : Timestep index (1-based).
- `juvenile_threshold` : Diameter threshold in cm below which a colony counts
  as juvenile. Provide a scalar `Float32` to apply the same value to all groups,
  a `Vector{Float32}` for per-group thresholds, or `nothing` to use the
  package defaults (default: `nothing`).

# Returns
`Vector{Float32}` : Mean juvenile cover in m^2, one element per functional
group.

# See Also
[`group_cover`](@ref), [`coral_cover`](@ref)
"""
function juvenile_cover(
    reef_state::ReefState,
    ts::Int64;
    juvenile_threshold::Union{Nothing,Float32,Vector{Float32}}=nothing
)::Vector{Float32}
    n_grp = n_groups(reef_state)
    n_loc = n_locations(reef_state)
    means = zeros(Float32, n_grp)

    if isnothing(juvenile_threshold)
        mature_sizes = mature_size_thresholds(n_grp)
    else
        if !(juvenile_threshold isa Vector)
            mature_sizes = fill(juvenile_threshold, n_grp)
        else
            mature_sizes = juvenile_threshold
        end
    end

    for grp in 1:n_grp
        total_cover = 0.0f0
        grp_mature = mature_sizes[grp]
        for loc in 1:n_loc
            pop = coral_population(reef_state, ts, loc, grp)
            juveniles = pop[0.0f0 .< pop .< grp_mature]
            if !isempty(juveniles)
                total_cover += cover_cm_to_m2(juveniles)
            end
        end
        means[grp] = total_cover / n_loc
    end

    return means
end

function juvenile_cover_timeseries(
    reef_state::ReefState;
    juvenile_threshold::Union{Nothing,Float32,Vector{Float32}}=nothing
)::Matrix{Float32}
    n_ts = n_timesteps(reef_state)
    n_grp = n_groups(reef_state)
    means = zeros(Float32, n_ts, n_grp)

    if isnothing(juvenile_threshold)
        mature_sizes = mature_size_thresholds(n_grp)
    else
        if !(juvenile_threshold isa Vector)
            mature_sizes = fill(juvenile_threshold, n_grp)
        else
            mature_sizes = juvenile_threshold
        end
    end

    for ts in 1:n_ts
        means[ts, :] = juvenile_cover(reef_state, ts; juvenile_threshold=mature_sizes)
    end

    return means
end

"""
    generate_example_environment(
        n_years::Int64,
        n_locations::Int64;
        rng::AbstractRNG=Random.GLOBAL_RNG,
        start_year::Int64=2020,
        with_dhw=true,
        warming_rate::Float32=0.15f0,
        seasonal_amplitude::Float32=1.2f0,
        dhw_threshold::Float32=4.0f0,
        noise_amplitude::Float32=0.9f0
    )

Generate synthetic environmental data for coral reef modeling, specifically Degree Heating
Weeks (DHW) trajectories that simulate realistic marine heatwave patterns under climate
change scenarios.

# Extended help

Generate plausible DHW time series by combining multiple environmental components:

1. **Long-term warming trend**: Simulates gradual ocean warming (like RCP4.5 scenarios)
2. **Seasonal cycles**: Models natural temperature variations throughout the year
3. **Weather noise**: Adds realistic short-term temperature fluctuations
4. **Spatial variation**: Creates location-specific temperature offsets
5. **Acute heatwave events**: Superimposes extreme marine heatwave events
6. **DHW accumulation**: Converts temperature anomalies to ecologically-relevant DHW values

The DHW calculation follows coral bleaching research where:
- DHW accumulates when temperatures exceed a threshold (default 4°C above baseline)
- Values decay over time when temperatures drop
- Extreme events can cause rapid DHW spikes that lead to mass bleaching

## Temperature Anomaly Construction
For each location and timestep, the temperature anomaly is built from:

```julia
temp_anomaly = warming_trend + seasonal_cycle + weather_noise + spatial_offset
```

Where:
- **warming_trend**: Linear increase over time (`warming_rate * years_elapsed`)
- **seasonal_cycle**: Sinusoidal pattern with amplitude that increases over time
- **weather_noise**: Random normal variations that get larger in later years
- **spatial_offset**: Location-specific random offset (0 - 0.8°C)

## DHW Accumulation Rules
- **Above threshold**: DHW accumulates as `(temp_anomaly - threshold) / 4.0`
- **Below threshold**: DHW decays rapidly (`previous_DHW * 0.7`)
- **During heating**: DHW decays slowly (`previous_DHW * 0.92`)
- **Soft cap**: Values above 20 DHW are dampened but can still fluctuate

## Acute Event Generation
The function adds realistic extreme heatwave events:
- **Frequency**: ~1 event per year on average (`n_timesteps / 12`)
- **Probability**: Increases over time (simulating worsening climate)
- **Duration**: 2-5+ weeks, longer in later years
- **Intensity**: 8-25+ DHW, stronger in later years
- **Shape**: Rapid onset (30% of duration) → peak → gradual decline (30% of duration)

## Ecological Realism
The parameters are tuned based on coral bleaching research:
- **4 DHW**: Threshold where bleaching typically begins
- **8+ DHW**: Significant bleaching and mortality expected
- **20+ DHW**: Severe bleaching events (soft-capped with fluctuations)

# Arguments
- `n_years`: Number of time steps to simulate (in years)
- `n_locations`: Number of spatial locations across the reef system
- `rng`: Random number generator for reproducible results
- `start_year`: Starting year for the simulation (default: 2020)
- `with_dhw`: Whether to generate DHW data or return zeros (default: true)
- `warming_rate`: Rate of long-term warming per year in °C (default: 0.15°C/year)
- `seasonal_amplitude`: Strength of seasonal temperature cycles (default: 1.2°C)
- `dhw_threshold`: Temperature threshold above which DHW accumulates (default: 4.0°C)
- `noise_amplitude`: Magnitude of random weather variations (default: 0.9°C)
"""
function generate_example_dhw(
    n_years::Int64,
    n_locations::Int64;
    rng::AbstractRNG=Random.GLOBAL_RNG,
    start_year::Int64=2020,
    with_dhw=true,
    warming_rate::Float32=0.15f0,
    seasonal_amplitude::Float32=1.2f0,
    dhw_threshold::Float32=4.0f0,
    noise_amplitude::Float32=0.9f0
)::Matrix{Float32}
    years = range(start_year; length=n_years) .- start_year
    dhw_data = zeros(Float32, n_years, n_locations)

    if with_dhw
        for loc in 1:n_locations
            # Location-specific random offset to create spatial variation
            spatial_offset = rand(rng) * 0.8f0  # Increased spatial variation

            # Track consecutive weeks above threshold
            weeks_above_threshold = 0

            # Generate temperature anomaly time series
            for t in 1:n_years
                # Long-term warming trend
                warming_trend = warming_rate * years[t]

                # Seasonal cycle with increasing amplitude over time
                seasonal_scaling = 1.0f0 + 0.2f0 * (years[t] / years[end])
                seasonal_cycle =
                    seasonal_amplitude * seasonal_scaling * sin(2π * (t % 12) / 12)

                # Random weather variations with increased variability over time
                weather_scaling = 1.0f0 + 0.3f0 * (years[t] / years[end])
                weather_noise = randn(rng) * noise_amplitude * weather_scaling

                # Combined temperature anomaly
                temp_anomaly = (
                    warming_trend +
                    seasonal_cycle +
                    weather_noise +
                    spatial_offset
                )

                prev_dhw = t > 1 ? dhw_data[t - 1, loc] : 0.0f0

                # Convert temperature anomaly to DHW with potential acute events
                if temp_anomaly > dhw_threshold
                    weeks_above_threshold += 1

                    # Base DHW accumulation
                    dhw_accumulation = (temp_anomaly - dhw_threshold) / 4.0f0

                    # Add possibility of acute temperature spikes
                    if weeks_above_threshold >= 2
                        # Chance of acute event increases with warming trend
                        acute_probability = min(0.2f0 * (1.0f0 + warming_trend), 0.4f0)

                        if rand(rng) < acute_probability
                            # Generate acute spike with magnitude increasing over time
                            time_factor = years[t] / years[end]
                            base_spike = 3.0f0 + 2.0f0 * time_factor  # Spikes get larger over time
                            spike_magnitude = rand(rng) * base_spike + 2.0f0
                            dhw_accumulation += spike_magnitude
                        end
                    end

                    # Calculate new DHW with modified decay
                    # Reduce value for slower decay during heating
                    base_dhw = prev_dhw * 0.92f0
                    raw_dhw = base_dhw + dhw_accumulation

                    # Apply soft cap with fluctuations
                    soft_cap = 20.0f0
                    if raw_dhw > soft_cap
                        excess = raw_dhw - soft_cap
                        damping_factor = 1.0f0 / (1.0f0 + 0.3f0 * excess)

                        # Larger fluctuations in later years
                        time_factor = years[t] / years[end]
                        max_fluctuation = 4.0f0 + 2.0f0 * time_factor
                        fluctuation =
                            (rand(rng) - 0.5f0) * min(max_fluctuation, excess * 0.6f0)

                        dhw_data[t, loc] =
                            soft_cap + (excess * damping_factor) + fluctuation
                    else
                        dhw_data[t, loc] = raw_dhw
                    end
                else
                    # Reset counter and apply faster decay when below threshold
                    weeks_above_threshold = 0
                    dhw_data[t, loc] = max(0.0f0, prev_dhw * 0.7f0)
                end
            end

            # Add extreme marine heatwave events
            # lower denominator for more events
            n_extreme_events = floor(Int, n_years / 12)

            for _ in 1:n_extreme_events
                event_time = rand(rng, 1:n_years)
                time_progress = years[event_time] / years[end]
                event_probability = time_progress * 1.8f0  # Higher probability in later years

                if rand(rng, Float32) < event_probability
                    # Duration increases with time
                    base_duration = 2:5
                    extra_duration = rand(rng, 0:floor(Int, 3 * time_progress))
                    event_duration = rand(rng, base_duration) + extra_duration

                    # Base magnitude increases with time (8 - 17 DHW)
                    base_magnitude = 8.0f0 + 17.0f0 * time_progress
                    event_magnitude = rand(rng) * 5.0f0 + base_magnitude

                    # Add the extreme event with realistic onset/decline
                    for t in event_time:min(event_time + event_duration, n_years)
                        relative_pos = (t - event_time) / event_duration
                        if relative_pos <= 0.3f0
                            # Rapid onset
                            scaling = relative_pos / 0.3f0
                        elseif relative_pos >= 0.7f0
                            # Gradual decline
                            scaling = 1.0f0 - ((relative_pos - 0.7f0) / 0.3f0)
                        else
                            # Peak
                            scaling = 1.0f0
                        end

                        dhw_value = event_magnitude * scaling
                        dhw_data[t, loc] = max(dhw_data[t, loc], dhw_value)
                    end
                end
            end
        end
    end

    return dhw_data
end

"""
    generate_example_environment(
        n_years::Int64,
        n_locations::Int64;
        rng::AbstractRNG=Random.GLOBAL_RNG,
        start_year::Int64=2020,
        with_dhw=true,
        warming_rate::Float32=0.15f0,
        seasonal_amplitude::Float32=1.2f0,
        dhw_threshold::Float32=4.0f0,
        noise_amplitude::Float32=0.9f0
    )::DimArray

Generate a synthetic degree heating week (DHW) environment for `n_years` timesteps
across `n_locations` locations, suitable for use as the `env_layer` argument to
`run_model!`.

The generated series combines a long-term warming trend, a seasonal cycle, random
weather noise, and occasional acute thermal spikes and extreme marine heatwave
events, producing DHW trajectories with plausible variability for testing and
demonstration purposes. Set `with_dhw=false` to return an all-zero DHW layer.

# Arguments
- `n_years::Int64` : Number of annual timesteps to generate.
- `n_locations::Int64` : Number of locations to generate.
- `rng::AbstractRNG` : Random number generator (default: `Random.GLOBAL_RNG`).
- `start_year::Int64` : Calendar year of the first timestep (default: `2020`).
- `with_dhw` : If `false`, returns a zeroed DHW layer instead of generating one
  (default: `true`).
- `warming_rate::Float32` : Strength of the long-term warming trend (default: `0.15f0`).
- `seasonal_amplitude::Float32` : Amplitude of the seasonal temperature cycle
  (default: `1.2f0`).
- `dhw_threshold::Float32` : Temperature anomaly above which DHW begins accumulating
  (default: `4.0f0`).
- `noise_amplitude::Float32` : Amplitude of random weather noise (default: `0.9f0`).

# Returns
`DimArray` : A `(timestep, location, variable)` array with a single `:dhw` variable.

# See Also
[`generate_environment`](@ref)
"""
function generate_example_environment(
    n_years::Int64,
    n_locations::Int64;
    rng::AbstractRNG=Random.GLOBAL_RNG,
    start_year::Int64=2020,
    with_dhw=true,
    warming_rate::Float32=0.15f0,
    seasonal_amplitude::Float32=1.2f0,
    dhw_threshold::Float32=4.0f0,
    noise_amplitude::Float32=0.9f0
)::DimArray
    dhw_data::Matrix{Float32} = generate_example_dhw(
        n_years, n_locations;
        rng=rng, start_year=start_year, with_dhw=with_dhw,
        warming_rate=warming_rate, seasonal_amplitude=seasonal_amplitude,
        dhw_threshold=dhw_threshold, noise_amplitude=noise_amplitude
    )
    v_axes = (
        Dim{:timestep}(1:n_years),
        Dim{:location}(1:n_locations),
        Dim{:variable}([:dhw])
    )
    return DimArray(reshape(dhw_data, n_years, n_locations, 1), v_axes)
end

"""
    generate_environment(dhw::Matrix{Float32}; start_year::Int64=2020)::DimArray
    generate_environment(dhw::DimArray; start_year::Int64=2020)::DimArray

Wrap user-supplied Degree Heating Weeks data in a correctly structured environment
DimArray, suitable for direct use with Kora.jl model runs.

`n_years` and `n_locations` are inferred from the input dimensions. Structure
creation is delegated to `generate_example_environment` so dimension names and
axis labels are always consistent. The synthetic DHW values produced by that
function are then replaced with the caller's real data.

# Arguments
- `dhw` : DHW data with shape `(n_timesteps, n_locations)`. Each row is one
  year (or timestep) and each column is one reef location. Accepts either a
  `Matrix{Float32}` or a 2D `DimArray` whose first dimension is timestep and
  second dimension is location.
- `start_year` : First year label for the timestep axis (default: 2020). Passed
  through to `generate_example_environment` for axis labelling only; it does not
  alter the data.

# Returns
A 3D `DimArray` with axes `(Dim{:timestep}, Dim{:location}, Dim{:variable})`
identical in structure to the output of `generate_example_environment`, with the
`:dhw` variable populated from `dhw`.

# Notes
Two advisory warnings are issued (not errors). A minimum-floor check fires when
`minimum(dhw) > 20`, because real DHW data always contains near-zero values
during non-bleaching periods -- a uniformly high floor is the primary indicator
that raw sea-surface temperature (~25-32 degrees C) was passed instead of DHW.
A ceiling check fires when `maximum(dhw) > 40`, approximately twice the ~20 DHW
projected under SSP5-8.5; values above this threshold are likely a data quality
issue rather than an intentional scenario.

# Examples
```jldoctest
julia> using Kora

julia> dhw = zeros(Float32, 10, 5);

julia> env = generate_environment(dhw);

julia> size(env)
(10, 5, 1)
```

# See Also
[`generate_example_environment`](@ref)
"""
function generate_environment(dhw::Matrix{Float32}; start_year::Int64=2020)::DimArray
    n_years, n_locs = size(dhw)

    if n_years == 0 || n_locs == 0
        throw(
            ArgumentError(
                "DHW matrix must have at least one timestep and one location, " *
                "got size $(size(dhw))"
            )
        )
    end

    if any(dhw .< 0.0f0)
        throw(ArgumentError(
            "DHW values must be non-negative; found values below zero"
        ))
    end

    # A high minimum across all locations and timesteps is the primary indicator
    # that raw SST (typically 25-32 degrees C, never near zero) has been supplied
    # instead of DHW (which should contain many near-zero values during non-bleaching
    # periods and early simulation years).
    if minimum(dhw) > 20.0f0
        @warn "Minimum DHW value is $(minimum(dhw)) across all locations and timesteps. " *
            "Real DHW data should include near-zero values during non-bleaching periods. " *
            "A uniformly high floor may indicate raw sea-surface temperature was passed " *
            "instead of accumulated degree heating weeks."
    end

    # Values above 60 DHW are approximately three times the ~20 DHW projected under SSP5-8.5
    # and are likely a data quality issue rather than an intentional scenario.
    if maximum(dhw) > 60.0f0
        @warn "DHW values exceed 60 (maximum = $(maximum(dhw))). This is roughly three times " *
            "the ~20 DHW projected under SSP5-8.5. Consider checking for data quality issues " *
            "or confirming the scenario is intentionally extreme."
    end

    env = generate_example_environment(
        n_years, n_locs; start_year=start_year, with_dhw=false
    )

    env.data[:, :, 1] .= dhw

    return env
end

function generate_environment(dhw::DimArray; start_year::Int64=2020)::DimArray
    if ndims(dhw) != 2
        throw(
            ArgumentError(
                "DHW DimArray must be 2D with dimensions (timestep, location), " *
                "got $(ndims(dhw))D"
            )
        )
    end

    if size(dhw, 1) == 0 || size(dhw, 2) == 0
        throw(
            ArgumentError(
                "DHW DimArray dimensions must be non-zero, got size $(size(dhw))"
            )
        )
    end

    return generate_environment(
        convert(Matrix{Float32}, dhw.data); start_year=start_year
    )
end
