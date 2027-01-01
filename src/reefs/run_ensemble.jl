function _alloc_ensemble_results(
    n_ts::Int, n_locs::Int, n_grps::Int, n_ensemble::Int
)
    return (
        zeros(Float32, n_ts, n_locs, n_ensemble),
        zeros(Float32, n_ts, n_locs, n_grps, n_ensemble),
        zeros(Float32, n_ts, n_locs, n_grps, n_ensemble),
        zeros(Float32, n_ts, n_locs, n_grps, 2, n_ensemble)
    )
end

function _collect_member!(
    ensemble_cover::Array{Float32,3},
    ensemble_group_cover::Array{Float32,4},
    ensemble_juvenile_cover::Array{Float32,4},
    ensemble_wild_dhw_tolerances::Array{Float32,5},
    reef_state::ReefState,
    i::Int,
    n_ts::Int,
    n_locs::Int,
    n_grps::Int
)
    mature_sizes = mature_size_thresholds(n_grps)
    @inbounds for ts in 1:n_ts
        @inbounds for loc in 1:n_locs
            loc_cover = 0.0f0
            for grp in 1:n_grps
                pop = coral_population(reef_state, ts, loc, grp)
                grp_cover = sum(cover_cm_to_m2.(pop))
                ensemble_group_cover[ts, loc, grp, i] = grp_cover
                ensemble_juvenile_cover[ts, loc, grp, i] = sum(
                    cover_cm_to_m2.(pop[pop .< mature_sizes[grp]])
                )
                ensemble_wild_dhw_tolerances[ts, loc, grp, 1, i] = reef_state.wild_dhw_tolerances[
                    ts, loc, grp, 1
                ]
                ensemble_wild_dhw_tolerances[ts, loc, grp, 2, i] = reef_state.wild_dhw_tolerances[
                    ts, loc, grp, 2
                ]
                loc_cover += grp_cover
            end
            ensemble_cover[ts, loc, i] = loc_cover
        end
    end
end

"""
    run_ensemble!(
        reef_state::ReefState,
        env_conditions::DimArray,
        ensemble_params::Matrix{Float64};
        deterministic_init::Bool=false,
        rng::AbstractRNG=Random.GLOBAL_RNG
    )

Run an ensemble of simulations, one per column of `ensemble_params`, reusing
`reef_state` across members (reset between each run via `set_population!`).

Let `N = n_groups(reef_state)`. When `ensemble_params` has exactly `6 + 7N`
rows (41 for the bundled five), rows `7:(6 + 7N)` are the Part 5 v2
per-(group, size-class) composition weights that `set_population!` already
dispatched on; `run_model!` runs with default recruitment, same as the plain
per-group case. Otherwise, when `ensemble_params` has more than `6 + 2N` rows
(16 for the bundled five), rows `7 + 2N` through `6 + 2N + N` are interpreted
as per-group location scalers passed to `assign_scalers!`, and the final two
rows as `recruits` and `self_seed` parameters forwarded to `run_model!`.

`env_conditions` must be a 3D `DimArray` with axes
`(Dim{:timestep}, Dim{:location}, Dim{:variable})` containing at minimum a
`:dhw` variable slice.

# Arguments
- `reef_state` : `ReefState` used as the simulation template. Mutated during
  each member run; contents after the call reflect only the last ensemble member.
- `env_conditions` : Environmental forcing data (DimArray) shared across all members.
- `ensemble_params` : Parameter matrix of shape `(n_params, n_members)`. Each
  column defines one ensemble member. The population rows are consumed by
  `set_population!` (see above for the per-`n_groups` row layout).
- `deterministic_init` : If `true`, each member's initial colony diameters are set to
  fixed quantiles of the group log-normal size distributions instead of random draws
  (forwarded to `set_population!` as `deterministic=true`; default `false`).
- `rng` : Random number generator (default: `Random.GLOBAL_RNG`).

# Returns
`NamedTuple` with the fields listed below.

- `cover::Array{Float32,3}` : Total coral cover in m^2 with shape
  `(n_timesteps, n_locations, n_members)`.
- `group_cover::Array{Float32,4}` : Per-group cover in m^2 with shape
  `(n_timesteps, n_locations, n_groups, n_members)`.
- `juvenile_cover::Array{Float32,4}` : Sub-mature coral cover in m^2 with shape
  `(n_timesteps, n_locations, n_groups, n_members)`.
- `wild_dhw_tolerances::Array{Float32,5}` : DHW tolerance statistics with shape
  `(n_timesteps, n_locations, n_groups, 2, n_members)`. The third inner
  dimension holds mean (index 1) and standard deviation (index 2).
- `params::Matrix{Float64}` : The input `ensemble_params` unchanged.

# See Also
[`run_model!`](@ref), [`set_population!`](@ref), [`assign_scalers!`](@ref)
"""
function run_ensemble!(
    reef_state::ReefState,
    env_conditions::DimArray,
    ensemble_params::Matrix{Float64};
    deploy_dhw_tol::Float32=0.0f0,
    init_dhw_tol_mean=nothing,
    init_dhw_tol_std=nothing,
    h²::Float32=0.3f0,
    deterministic_init::Bool=false,
    rng::AbstractRNG=Random.GLOBAL_RNG
)
    return run_ensemble!(
        reef_state,
        Matrix{Float32}(env_conditions[:, :, At(:dhw)].data),
        ensemble_params;
        deploy_dhw_tol=deploy_dhw_tol,
        init_dhw_tol_mean=init_dhw_tol_mean,
        init_dhw_tol_std=init_dhw_tol_std,
        h²=h²,
        deterministic_init=deterministic_init,
        rng=rng
    )
end

function run_ensemble!(
    reef_state::ReefState,
    dhw::Matrix{Float32},
    ensemble_params::Matrix{Float64};
    deploy_dhw_tol::Float32=0.0f0,
    init_dhw_tol_mean=nothing,
    init_dhw_tol_std=nothing,
    h²::Float32=0.3f0,
    deterministic_init::Bool=false,
    rng::AbstractRNG=Random.GLOBAL_RNG
)
    n_ensemble = size(ensemble_params, 2)
    n_ts = n_timesteps(reef_state)
    n_locs = n_locations(reef_state)
    n_grps = n_groups(reef_state)

    # Resolve tolerance defaults from the reef's group count (bundled five keep
    # their fitted values; other counts get prefix-or-pad defaults).
    # Element-at-a-time loop (no runtime splatting), trim-safe for WasmTarget.
    #
    # The resolved vectors are ascribed to a concrete Vector{Float32} BEFORE the
    # per-member kwcalls below. Without the ascription the locals stay union-typed
    # (Union{Vector{Float32},Nothing} or, when the caller passes a Float64 vector,
    # Union{Vector{Float32},Vector{Float64}}), and WasmTarget leaves a Core.kwcall
    # carrying union-typed fields unresolved -- the "type incompatibility when
    # transforming from/to JS" failure seen on the wasm worker path. The same
    # concrete-before-kwcall discipline is applied in set_population! (interface.jl).
    _tol_mean = if init_dhw_tol_mean === nothing
        _v = Vector{Float32}(undef, n_grps)
        for g in 1:n_grps
            _v[g] = g <= length(Kora._bundled_init_dhw_tol_mean) ?
                Kora._bundled_init_dhw_tol_mean[g] : Kora._bundled_init_dhw_tol_mean[end]
        end
        _v
    else
        Vector{Float32}(init_dhw_tol_mean)
    end
    _tol_std = if init_dhw_tol_std === nothing
        founder_dhw_tolerance_std(n_grps)
    else
        Vector{Float32}(init_dhw_tol_std)
    end

    ec, egc, ejc, ewdt = _alloc_ensemble_results(n_ts, n_locs, n_grps, n_ensemble)

    for i in 1:n_ensemble
        params = ensemble_params[:, i]
        set_population!(
            reef_state, params;
            init_dhw_tol_mean=_tol_mean, init_dhw_tol_std=_tol_std,
            deterministic=deterministic_init, rng=rng
        )
        if length(params) == 6 + n_grps * 7
            # Part 5 v2 size-class case: set_population! already dispatched to
            # the size-class initializer above; no scalers/recruitment rows
            # here, so run with default recruitment like the plain per-group case.
            run_model!(
                reef_state, dhw;
                deploy_dhw_tol=deploy_dhw_tol, founder_dhw_tol_std=_tol_std, h²=h², rng=rng
            )
        elseif length(params) > 6 + 2n_grps
            expected = 6 + 2n_grps + n_grps + 2
            length(params) == expected || throw(
                ArgumentError(
                    "ensemble_params has $(length(params)) rows; expected $expected " *
                    "($(6 + 2n_grps) population + $n_grps scalers + 2 recruitment)"
                )
            )
            assign_scalers!(reef_state, params[(7 + 2n_grps):(6 + 2n_grps + n_grps)])
            run_model!(reef_state, dhw;
                recruits=Float32(params[end - 1]),
                self_seed=Float32(params[end]),
                deploy_dhw_tol=deploy_dhw_tol,
                founder_dhw_tol_std=_tol_std,
                h²=h²,
                rng=rng
            )
        else
            run_model!(
                reef_state, dhw;
                deploy_dhw_tol=deploy_dhw_tol, founder_dhw_tol_std=_tol_std, h²=h², rng=rng
            )
        end
        _collect_member!(ec, egc, ejc, ewdt, reef_state, i, n_ts, n_locs, n_grps)
    end

    return (
        cover=ec,
        group_cover=egc,
        juvenile_cover=ejc,
        wild_dhw_tolerances=ewdt,
        params=ensemble_params
    )
end

"""
    summarize_ensemble(ensemble_results, area; quantiles=[0.025, 0.5, 0.975])

Calculate summary statistics across ensemble members.

# Returns
NamedTuple with mean, median, and quantiles of ensemble predictions
"""
function summarize_ensemble(ensemble_results, area; quantiles=[0.025, 0.5, 0.975])
    cover = ensemble_results.cover
    n_ts, n_locs, n_ensemble = size(cover)

    # Convert to percentage
    cover_pct = (cover ./ area) .* 100.0

    # Calculate statistics across ensemble dimension
    mean_cover = mean(cover_pct; dims=3)[:, :, 1]
    median_cover = median(cover_pct; dims=3)[:, :, 1]

    # Calculate quantiles
    quantile_cover = zeros(Float32, n_ts, n_locs, length(quantiles))
    for ts in 1:n_ts, loc in 1:n_locs
        quantile_cover[ts, loc, :] = quantile(cover_pct[ts, loc, :], quantiles)
    end

    return (
        mean=mean_cover,
        median=median_cover,
        quantiles=quantile_cover,
        quantile_levels=quantiles
    )
end
