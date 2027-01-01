"""Methods to support calibration."""

"""
    assign_scalers!(reef_state::ReefState, x::Vector)::Nothing

Assign growth and survival scalers, assuming they are identical for each location.
"""
function assign_scalers!(reef_state::ReefState, x::Vector)::Nothing
    n_grps = n_groups(reef_state)

    # Modify location scalers
    growth_scalers = x[1:n_grps]
    # survival_scalers = x[(n_grps + 1):end]
    # collated = collect(zip(growth_scalers, survival_scalers))

    for i in 1:n_grps
        # reef_state.location_scalers[:, :, i] .= collated[i]
        reef_state.location_scalers[1, :, i] .= growth_scalers[i]
    end

    return nothing
end

"""
    set_population!(reef_state::ReefState, x::Vector; deterministic=false, rng=Random.GLOBAL_RNG)::Nothing

Set the initial population state. Initial colony diameters are drawn with `rng`; pass a
seeded RNG for reproducible initial populations. With `deterministic=true` the diameters
are instead fixed quantiles of the same truncated log-normal (see
[`initialize_coral_population!`](@ref)), independent of `rng`. This applies to the
plain and size-distribution-override cases and is ignored for the size-class case.

Let `N = n_groups(reef_state)`. `length(x)`-based dispatch on the
population-shape rows: `1 + N` is the plain per-group case (rows
`2:(1 + N)` are `group_proportions`), `> 6 + N` (and `!= 6 + 7N`) is the
calibration size-distribution-override case (rows `7:(6 + 2N)` are per-group
`(μ, σ)` pairs), and exactly `6 + 7N` is the Part 5 v2 size-class case
(rows `7:(6 + 7N)` are a flattened `(N, 7)` weight grid, dispatched to the
size-class `initialize_coral_population!` overload instead). For the bundled
five groups these are the familiar 6, 16 and 41-row cases.
"""
function set_population!(
    reef_state::ReefState,
    x::Vector;
    init_dhw_tol_mean=nothing,
    init_dhw_tol_std=nothing,
    deterministic::Bool=false,
    rng::AbstractRNG=Random.GLOBAL_RNG
)::Nothing
    n_grps = n_groups(reef_state)
    pop_density = x[1]
    total_initial_pop = ceil(
        Int64, floor(Int64, pop_density) * reef_state.carrying_capacity[1]
    )

    # Size-class case: flattened (n_groups, 7) weight grid. `6 + 7N` never
    # coincides with any other case's length for a given N.
    if length(x) == 6 + n_grps * 7
        size_class_weight = Matrix{Float32}(undef, n_grps, 7)
        for g in 1:n_grps, b in 1:7
            size_class_weight[g, b] = Float32(x[6 + (g - 1) * 7 + b])
        end
        _tm = _resolve_init_dhw_tol_mean(init_dhw_tol_mean, n_grps)
        _ts = _resolve_init_dhw_tol_std(init_dhw_tol_std, n_grps)
        initialize_coral_population!(
            reef_state, 1, total_initial_pop, size_class_weight;
            init_dhw_tol_mean=_tm, init_dhw_tol_std=_ts,
            rng=rng
        )
        return nothing
    end

    if length(x) > 6
        # Calibration size-distribution override: rows 7:(6 + 2N) hold the per-group
        # truncated log-normal parameters (μ, σ) in cm.
        _x = Float32.(x[7:(6 + 2n_grps)])
        # Vector-of-pairs form; the Vector override in initialize_coral_population!
        # is wrapped, and plain indexing stays trim-safe for WasmTarget.
        size_dist = [(_x[i], _x[i + n_grps]) for i in 1:n_grps]
    else
        size_dist = Kora.size_distribution(n_grps)
    end

    # Proportion of each functional group
    proportions = Float32.(x[2:(1 + n_grps)])
    # Resolve the tolerance defaults to concrete Vector{Float32} values HERE,
    # not inside the callee: the inner keyword call must receive a concretely
    # typed NamedTuple. WasmTarget's trim verifier leaves a keyword call whose
    # arguments are union-typed (Core.kwcall of an abstract NamedTuple)
    # unresolved, which fails at run time in the wasm build.
    _tm = _resolve_init_dhw_tol_mean(init_dhw_tol_mean, n_grps)
    _ts = _resolve_init_dhw_tol_std(init_dhw_tol_std, n_grps)
    initialize_coral_population!(
        reef_state, 1, total_initial_pop; group_proportions=proportions, size_dist=size_dist,
        init_dhw_tol_mean=_tm, init_dhw_tol_std=_ts,
        deterministic=deterministic, rng=rng
    )

    return nothing
end

"""
    _resolve_init_dhw_tol_mean(v, n_grps)::Vector{Float32}
    _resolve_init_dhw_tol_std(v, n_grps)::Vector{Float32}

Resolve a `nothing` tolerance default (or a short/oversized supplied vector)
to a concrete `Vector{Float32}` of length `n_grps`: the bundled five keep
their fitted values exactly; other counts get prefix-or-pad defaults. Done
before any keyword call so the callee's NamedTuple stays concretely typed
(trim-safe for WasmTarget; element-at-a-time loops, no runtime splatting).
"""
function _resolve_init_dhw_tol_mean(v::Union{Nothing,AbstractVector}, n_grps::Int)::Vector{Float32}
    out = Vector{Float32}(undef, n_grps)
    if v === nothing
        for g in 1:n_grps
            out[g] = g <= length(Kora._bundled_init_dhw_tol_mean) ?
                Kora._bundled_init_dhw_tol_mean[g] : Kora._bundled_init_dhw_tol_mean[end]
        end
    else
        for g in 1:n_grps
            out[g] = Float32(v[min(g, length(v))])
        end
    end
    return out
end

function _resolve_init_dhw_tol_std(v::Union{Nothing,AbstractVector}, n_grps::Int)::Vector{Float32}
    v === nothing && return founder_dhw_tolerance_std(n_grps)
    out = Vector{Float32}(undef, n_grps)
    for g in 1:n_grps
        out[g] = Float32(v[min(g, length(v))])
    end
    return out
end

"""
    mean_colony_cover_m2()::Float32

Expected cover (m²) per colony, averaged across all functional groups. Computed
analytically from the truncated log-normal size distributions used by
`initialize_coral_population!`. Useful for converting a target cover fraction
to an initial colony count.

For X ~ TruncLN(μ, σ, 0, b): E[X²] = exp(2μ + 2σ²) · Φ((ln b − μ − 2σ²)/σ) / Φ((ln b − μ)/σ),
where Φ is the standard normal CDF approximated via `rational_erf`.
"""
function mean_colony_cover_m2()::Float32
    dists = size_distribution()
    edges = bin_edges()
    n_grps = size(edges, 1)
    total = 0.0
    for grp in 1:n_grps
        μ, σ = Float64(dists[grp, 1]), Float64(dists[grp, 2])
        b = Float64(maximum(edges[grp, :]))
        lnb = log(b)
        σ² = σ * σ
        # Φ(x) = (1 + erf(x / √2)) / 2, using the bespoke rational_erf
        c = 0.7071067811865476
        phi_num = (1.0 + rational_erf(((lnb - μ - 2.0 * σ²) / σ) * c)) * 0.5
        phi_den = (1.0 + rational_erf(((lnb - μ) / σ) * c)) * 0.5
        ex2 = exp(2.0 * μ + 2.0 * σ²) * phi_num / phi_den
        total += ex2 * Float64(_pi_f32) * 0.25 * Float64(_cover_scale)
    end
    return Float32(total / n_grps)
end
