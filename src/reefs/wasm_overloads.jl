# Positional-only overloads and WASM-specific entry helpers for WasmTarget compilation.
#
# WasmTarget emits wrong GC type indices when compiling Julia kwarg dispatch machinery
# (sym_in / _throw_argerror). These methods either add genuinely new positional signatures
# (different arg count from existing kwarg methods) or use renamed _wasm_* prefixes to
# avoid the method-overwrite restriction during Module precompilation.
#
# Included after all other reef source files so the originals are already defined.

# ── space_constraint (3-arg) ──────────────────────────────────────────────────
# Original: space_constraint(x, k; x0=0.96f0)  [2 positional + kwarg]
# New:      space_constraint(x, k, x0)          [3 positional — genuinely new]

@inline function space_constraint(x::F, k::F, x0::F)::F where {F<:Float32}
    if x >= 1.0f0
        return 0.0f0
    end
    return 1.0f0 / (1.0f0 + _euler_f32b^(k * (x - x0)))
end

# ── deploy_corals! (6-arg) ────────────────────────────────────────────────────
# Original: deploy_corals!(reef, ts, loc, n, grp; rng=GLOBAL_RNG)  [5 positional]
# New:      deploy_corals!(reef, ts, loc, n, grp, rng)              [6 positional]

function deploy_corals!(
    reef_state::ReefState, ts::Int64, loc::Int64, n::Int64, grp::Int64, rng::AbstractRNG
)::Nothing
    n_grps = n_groups(reef_state)
    sd = size_distribution(n_grps)
    edges = bin_edges(n_grps)[grp, :]
    μ_g, σ_g = sd[grp, 1], sd[grp, 2]
    deploy_sample = _sample_lognormal_bounded(
        μ_g, σ_g, 0.0, Float64(maximum(edges)), n, rng
    )
    return update_deployed_sample!(reef_state, ts, loc, grp, deploy_sample)
end

# ── update_coral_tolerances! (6-arg) ─────────────────────────────────────────
# Original: update_coral_tolerances!(reef, ts, loc, grp, n; h²=0.3f0)  [5 positional]
# New:      update_coral_tolerances!(reef, ts, loc, grp, n, h_sq)       [6 positional]

function update_coral_tolerances!(
    reef_state::ReefState,
    ts::Int64,
    loc::Int64,
    grp::Int64,
    n_recruits::Int64,
    h_sq::Float32
)::Nothing
    has_deployed = false
    @inbounds for i in eachindex(reef_state.deployed_population)
        if !isempty(reef_state.deployed_population[i])
            has_deployed = true
            break
        end
    end
    return update_coral_tolerances!(
        reef_state, ts, loc, grp, n_recruits, h_sq, has_deployed
    )
end

# 7-arg variant: caller supplies whether any deployed corals exist, avoiding the
# O(N) scan of `deployed_population` on every call.
function update_coral_tolerances!(
    reef_state::ReefState,
    ts::Int64,
    loc::Int64,
    grp::Int64,
    n_recruits::Int64,
    h_sq::Float32,
    has_deployed::Bool
)::Nothing
    if !has_deployed
        return _update_coral_tolerances_wild_only!(
            reef_state, ts, loc, grp, n_recruits, h_sq
        )
    end
    ts2 = ts - 2
    if ts2 <= 0
        ts2 = 1
    end
    ts1 = ts - 1
    if ts1 <= 0
        ts1 = 1
    end
    wild_mean_t2 = @inbounds reef_state.wild_dhw_tolerances[ts2, loc, grp, 1]
    deployed_mean_t2 = @inbounds reef_state.deployed_dhw_tolerances[ts2, loc, grp, 1]
    wild_prop_t2, deployed_prop_t2 = calculate_inheritance_proportions(
        reef_state, ts2, loc, grp
    )
    prev_mean_mixed = (wild_mean_t2 * wild_prop_t2) + (deployed_mean_t2 * deployed_prop_t2)
    wild_mean_t1 = @inbounds reef_state.wild_dhw_tolerances[ts1, loc, grp, 1]
    deployed_mean_t1 = @inbounds reef_state.deployed_dhw_tolerances[ts1, loc, grp, 1]
    wild_prop_t1, deployed_prop_t1 = calculate_inheritance_proportions(
        reef_state, ts1, loc, grp
    )
    mean_mixed = (wild_mean_t1 * wild_prop_t1) + (deployed_mean_t1 * deployed_prop_t1)
    recruit_mean = breeders(prev_mean_mixed, mean_mixed, h_sq)
    mature_size = mature_size_threshold(grp)
    wild_pop_t1 = @inbounds reef_state.wild_population[ts1, loc, grp]
    deployed_pop_t1 = @inbounds reef_state.deployed_population[ts1, loc, grp]
    n_existing_mature =
        count(wild_pop_t1 .>= mature_size) + count(deployed_pop_t1 .>= mature_size)
    prop = n_recruits / (n_recruits + n_existing_mature)
    new_grp_mean = Float32((recruit_mean * prop) + (mean_mixed * (1.0 - prop)))
    update_dhw_tol_mean!(reef_state, ts, loc, grp, new_grp_mean)

    # See `update_coral_tolerances!` in reef_dynamics.jl for why recruits are
    # blended toward the founder stdev rather than carrying the (possibly
    # narrowed) existing stdev forward unchanged.
    std_prev = @inbounds reef_state.wild_dhw_tolerances[ts1, loc, grp, 2]
    founder_std = founder_dhw_tolerance_std(n_groups(reef_state))[grp]
    new_grp_std = Float32((founder_std * prop) + (std_prev * (1.0 - prop)))
    return update_dhw_tol_std!(reef_state, ts, loc, grp, new_grp_std)
end

# ── initialize_coral_population! (4-arg) ─────────────────────────────────────
# Original: initialize_coral_population!(reef, loc, target; group_proportions, rng)  [3 positional]
# New:      initialize_coral_population!(reef, loc, target, rng)                     [4 positional]

function initialize_coral_population!(
    reef_state::ReefState, loc::Int64, target_pop_size::Int64, rng::AbstractRNG
)::Nothing
    return initialize_coral_population!(reef_state, loc, target_pop_size, rng, false)
end

# 5-positional form: `deterministic=true` sets each group's colony diameters to fixed
# quantiles of the same truncated log-normal (see the keyword method in ReefState.jl)
# and does not consume `rng`. Positional so that WasmTarget never sees kwarg dispatch.
function initialize_coral_population!(
    reef_state::ReefState,
    loc::Int64,
    target_pop_size::Int64,
    rng::AbstractRNG,
    deterministic::Bool
)::Nothing
    # Default group split: equal proportions across the reef's groups, matching
    # the keyword method in ReefState.jl. Tolerance means and size distributions
    # likewise resolve to reef-derived defaults there and here.
    n_grps = n_groups(reef_state)
    group_props = fill(1.0f0 / n_grps, n_grps)
    edges = bin_edges(n_grps)
    size_dist_all = size_distribution(n_grps)
    for grp in 1:n_grps
        n_samples = round(Int, target_pop_size * group_props[grp])
        mu_g, sigma_g = size_dist_all[grp, 1], size_dist_all[grp, 2]
        hi = Float64(maximum(edges[grp, :]))
        initial_population = if deterministic
            _quantile_lognormal_bounded(mu_g, sigma_g, hi, Int64(n_samples), grp)
        else
            _sample_lognormal_bounded(mu_g, sigma_g, 0.0, hi, n_samples, rng)
        end
        update_wild_sample!(reef_state, 1, loc, grp, initial_population)
    end
    n_locs2 = size(reef_state.wild_dhw_tolerances, 2)
    # Element-at-a-time loop (no runtime splatting), trim-safe for WasmTarget.
    tol_means = Vector{Float32}(undef, n_grps)
    for g in 1:n_grps
        tol_means[g] = g <= length(_bundled_init_dhw_tol_mean) ?
            _bundled_init_dhw_tol_mean[g] : _bundled_init_dhw_tol_mean[end]
    end
    founder_std = founder_dhw_tolerance_std(n_grps)
    for loc2 in 1:n_locs2, grp in 1:n_grps
        reef_state.wild_dhw_tolerances[1, loc2, grp, 1] = tol_means[grp]
        reef_state.wild_dhw_tolerances[1, loc2, grp, 2] = founder_std[grp]
    end
    return nothing
end

# ── initialize_reef (6-arg positional) ───────────────────────────────────────
# Original: initialize_reef(; n_timesteps, n_locs, ...) [all-kwarg, 0 positional]
# New:      initialize_reef(n_ts, n_locs, area, density, gm, sm) [6 positional]

function initialize_reef(
    n_timesteps::Int64,
    n_locs::Int64,
    area::Float64,
    density::Int64,
    growth_models::AbstractCoralBehavior,
    survival_models::AbstractCoralBehavior
)::ReefState
    # Group count follows the models' group count, not the bundled five: the
    # population/tolerance arrays below are sized to n_grps, so baking models
    # with fewer (or more) groups than the bundled five stays in bounds.
    n_grps = length(growth_models.models)
    n_surv = length(survival_models.models)
    if n_surv != n_grps
        throw(
            ArgumentError(
                "growth_models has $n_grps groups but survival_models has $n_surv; " *
                "group counts must match"
            )
        )
    end
    depths_val = 9.0f0

    location_scalers = fill(1.0f0, 2, n_locs, n_grps)
    wild_population = Array{Vector{Float32},3}(undef, n_timesteps, n_locs, n_grps)
    deployed_population = Array{Vector{Float32},3}(undef, n_timesteps, n_locs, n_grps)
    for i in eachindex(wild_population)
        wild_population[i] = Float32[]
        deployed_population[i] = Float32[]
    end
    deployment_times = zeros(Float32, n_timesteps, n_locs, n_grps)
    wild_dhw_tol = zeros(Float32, n_timesteps, n_locs, n_grps, 2)
    deployed_dhw_tol = zeros(Float32, n_timesteps, n_locs, n_grps, 2)
    mort = zeros(Float32, n_timesteps, n_locs, n_grps, 2)

    depths_vec = fill(depths_val, n_locs)
    area_vec = fill(Float32(area), n_locs)
    density_vec = fill(density, n_locs)

    # 5 is a per-m² colony-density scaling constant, not the group count.
    buffer_size = Int64(maximum(area_vec) * maximum(density_vec) * 5)
    reef_state = ReefState(
        wild_population,
        deployed_population,
        deployment_times,
        growth_models.models,
        survival_models.models,
        location_scalers,
        density_vec,
        depths_vec,
        wild_dhw_tol,
        deployed_dhw_tol,
        mort,
        area_vec,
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

# ── initialize_reef (7-arg positional, with depth) ───────────────────────────
# Original 6-arg: initialize_reef(n_ts, n_locs, area, density, gm, sm)
# New 7-arg:      initialize_reef(n_ts, n_locs, area, density, depth, gm, sm)

function initialize_reef(
    n_timesteps::Int64,
    n_locs::Int64,
    area::Float64,
    density::Int64,
    depth::Float64,
    growth_models::Kora.PolyGrowthModel{Float32},
    survival_models::Kora.PolySurvivalModel{Float32}
)::ReefState
    # Derive group labels from the models so the reef is sized to the models'
    # group count rather than the bundled five.
    Kora.initialize_reef(;
        n_timesteps=Int(n_timesteps), n_locs=Int(n_locs),
        area=area, density=Int(density), depths=depth,
        group_names=growth_models.names,
        growth_models=growth_models, survival_models=survival_models
    )
end

# Copy of the strictly positive entries of `src` (order preserved), using plain loops.
function _wasm_positive_copy(src::Vector{Float32})::Vector{Float32}
    n = 0
    @inbounds for i in 1:length(src)
        if src[i] > 0.0f0
            n += 1
        end
    end
    out = Vector{Float32}(undef, n)
    j = 0
    @inbounds for i in 1:length(src)
        if src[i] > 0.0f0
            j += 1
            out[j] = src[i]
        end
    end
    return out
end

# ── run_model! (6-arg positional) ────────────────────────────────────────────
# Original: run_model!(reef, dhw; recruits, self_seed, deploy_dhw_tol, rng)  [2 positional]
# New:      run_model!(reef, dhw, recruits, self_seed, deploy_dhw_tol, rng)  [6 positional]
#
# Differences from the kwarg version:
#   - deploy_corals! called with 6 positional args (rng explicit)
#   - update_coral_tolerances! called with 6 positional args (h_sq=0.3f0 explicit)
#   - apply_growth! dispatches to the modified no-kwarg version in reef_dynamics.jl

function run_model!(
    reef_state::ReefState,
    dhw::Matrix{Float32},
    recruits_rate::Float32,
    self_seed_rate::Float32,
    deploy_dhw_tol::Float32,
    rng::AbstractRNG
)::Nothing
    reset!(reef_state)

    timesteps::UnitRange{Int64} = 1:n_timesteps(reef_state)
    n_locs::Int64 = n_locations(reef_state)
    n_grps::Int64 = n_groups(reef_state)

    recruitment_proportion = recruits_rate
    self_seeding_proportion = self_seed_rate

    n_deploy = 0
    recruit_mu = 1.5f0
    recruit_sigma = 0.2f0

    carrying_cap = reef_state.carrying_capacity
    total_possible_colonies = carrying_cap .* reef_state.density

    inflection_points = growth_inflection_point(n_grps)
    maturity_thresholds = mature_size_thresholds(n_grps)

    recruits = Matrix{Vector{Float32}}(undef, n_locs, n_grps)
    for i in eachindex(recruits)
        recruits[i] = Float32[]
    end
    depth_coeffs = depth_coefficient.(reef_state.depths)
    pop_buffer = reef_state._pop_buffer

    reset!(reef_state)

    # True once any deploy_corals! call has run (replaces per-call full-array scan)
    has_deployed::Bool = false

    @inbounds for loc in 1:n_locs, grp in 1:n_grps
        if reef_state.deployment_times[1, loc, grp] > 0
            n_deploy_1 = Int64(reef_state.deployment_times[1, loc, grp])
            deploy_corals!(reef_state, 1, loc, n_deploy_1, grp, rng)
            has_deployed = true
            new_mean_1 = deploy_dhw_tol > 0.0f0 ? deploy_dhw_tol : reef_state.wild_dhw_tolerances[1, loc, grp, 1]
            reef_state.deployed_dhw_tolerances[1, loc, grp, 1] = new_mean_1
        end
    end

    @inbounds for loc in 1:n_locs, grp in 1:n_grps
        pop_buffer .= 0.0f0

        fill_wild_population_buffer!(
            reef_state, 1, loc, grp, recruits[loc, grp], pop_buffer
        )

        with_recruits = _wasm_positive_copy(pop_buffer)

        apply_survival!(reef_state, grp, with_recruits, rng)

        tols = @inbounds Vector{Float32}([
            reef_state.wild_dhw_tolerances[1, loc, grp, 1],
            reef_state.wild_dhw_tolerances[1, loc, grp, 2]
        ])
        new_mean, new_std, area_lost = bleaching_mortality!(
            with_recruits,
            dhw[1, loc],
            depth_coeffs[loc],
            tols,
            grp
        )
        reef_state.wild_dhw_tolerances[1, loc, grp, 1] = new_mean
        reef_state.wild_dhw_tolerances[1, loc, grp, 2] = new_std

        deployed_diams_1 = deployed_population(reef_state, 1, loc, grp)
        if !isempty(deployed_diams_1)
            deployed_diams_copy_1 = copy(deployed_diams_1)
            apply_survival!(reef_state, grp, deployed_diams_copy_1, rng)
            deployed_tols_1 = Vector{Float32}([
                reef_state.deployed_dhw_tolerances[1, loc, grp, 1],
                reef_state.wild_dhw_tolerances[1, loc, grp, 2]
            ])
            deployed_new_mean_1, _deployed_new_std_1, _deployed_area_lost_1 = bleaching_mortality!(
                deployed_diams_copy_1, dhw[1, loc], depth_coeffs[loc], deployed_tols_1, grp
            )
            reef_state.deployed_dhw_tolerances[1, loc, grp, 1] = deployed_new_mean_1
            update_deployed_sample!(
                reef_state, 1, loc, grp, deployed_diams_copy_1[deployed_diams_copy_1 .> 0.0f0]
            )
        end

        update_wild_sample!(reef_state, 1, loc, grp, _wasm_positive_copy(with_recruits))
    end

    recruits = Matrix{Vector{Float32}}(undef, n_locs, n_grps)
    for i in eachindex(recruits)
        recruits[i] = Float32[]
    end

    for ts in timesteps[2:end]
        prev_ts = ts - 1

        total_covers::Vector{Float32} = coral_cover(reef_state, prev_ts)

        for i in eachindex(recruits)
            empty!(recruits[i])
        end

        @inbounds for loc in 1:n_locs, grp in 1:n_grps
            prod = larval_production(reef_state, maturity_thresholds, prev_ts, loc, grp)
            prod = prod * self_seeding_proportion * recruitment_proportion

            all_pop = total_population(reef_state, prev_ts, loc)
            avail_d_for_recruitment = all_pop < total_possible_colonies[loc]
            if avail_d_for_recruitment
                available_space = max(carrying_cap[loc] - total_covers[loc], 0.0)
                prod = (prod / reef_state.carrying_capacity[loc]) * available_space
                settlement_prop = min.(
                    (available_space * 50),
                    prod
                )
                n_loc_recruits = floor(Int64, settlement_prop)
            else
                n_loc_recruits = 0
            end

            if n_loc_recruits > 0
                recruits[loc, grp] = rand_truncated_normal(
                    rng, recruit_mu, recruit_sigma, 0.5f0, 2.5f0, n_loc_recruits
                )
                update_coral_tolerances!(
                    reef_state, ts, loc, grp, n_loc_recruits, 0.3f0, has_deployed
                )
            else
                reef_state.wild_dhw_tolerances[ts, loc, grp, 1] = reef_state.wild_dhw_tolerances[
                    prev_ts, loc, grp, 1
                ]
                reef_state.wild_dhw_tolerances[ts, loc, grp, 2] = reef_state.wild_dhw_tolerances[
                    prev_ts, loc, grp, 2
                ]
            end

            # Deployment and natural recruitment are independent — the
            # deployed cohort's mean always carries forward, blended below
            # if a new deployment lands at this exact (ts, loc, grp).
            reef_state.deployed_dhw_tolerances[ts, loc, grp, 1] = reef_state.deployed_dhw_tolerances[
                prev_ts, loc, grp, 1
            ]

            if reef_state.deployment_times[ts, loc, grp] > 0
                n_deploy = Int64(reef_state.deployment_times[ts, loc, grp])
                n_existing = length(deployed_population(reef_state, prev_ts, loc, grp))
                new_deploy_mean = deploy_dhw_tol > 0.0f0 ? deploy_dhw_tol : reef_state.wild_dhw_tolerances[ts, loc, grp, 1]
                deploy_corals!(reef_state, ts, loc, n_deploy, grp, rng)
                has_deployed = true
                # Population-size-weighted blend with the surviving deployed
                # cohort — mirrors update_coral_tolerances!'s recruit-mixing
                # pattern instead of discarding the existing cohort's mean.
                existing_mean = reef_state.deployed_dhw_tolerances[prev_ts, loc, grp, 1]
                total_n = n_deploy + n_existing
                blended_mean = if total_n > 0
                    Float32((new_deploy_mean * n_deploy + existing_mean * n_existing) / total_n)
                else
                    new_deploy_mean
                end
                reef_state.deployed_dhw_tolerances[ts, loc, grp, 1] = blended_mean
            end
        end

        @inbounds for loc in 1:n_locs, grp in 1:n_grps
            pop_buffer .= 0.0f0

            fill_wild_population_buffer!(
                reef_state, prev_ts, loc, grp, recruits[loc, grp], pop_buffer
            )

            with_recruits = _wasm_positive_copy(pop_buffer)

            apply_survival!(reef_state, grp, with_recruits, rng)

            tols = @inbounds Vector{Float32}([
                reef_state.wild_dhw_tolerances[ts, loc, grp, 1],
                reef_state.wild_dhw_tolerances[ts, loc, grp, 2]
            ])
            new_mean, new_std, area_lost = bleaching_mortality!(
                with_recruits,
                dhw[ts, loc],
                depth_coeffs[loc],
                tols,
                grp
            )
            reef_state.wild_dhw_tolerances[ts, loc, grp, 1] = new_mean
            reef_state.wild_dhw_tolerances[ts, loc, grp, 2] = new_std

            # Merge any cohort deployed at this exact `ts` (written by
            # deploy_corals! above) with the surviving cohort carried forward
            # from prev_ts — overwriting here would silently discard one of
            # the two cohorts.
            prev_deployed_diams = deployed_population(reef_state, prev_ts, loc, grp)
            fresh_deployed_diams = deployed_population(reef_state, ts, loc, grp)
            if !isempty(prev_deployed_diams) || !isempty(fresh_deployed_diams)
                deployed_diams_copy = vcat(prev_deployed_diams, fresh_deployed_diams)
                apply_survival!(reef_state, grp, deployed_diams_copy, rng)
                deployed_tols = Vector{Float32}([
                    reef_state.deployed_dhw_tolerances[ts, loc, grp, 1],
                    reef_state.wild_dhw_tolerances[ts, loc, grp, 2]
                ])
                deployed_new_mean, _deployed_new_std, _deployed_area_lost = bleaching_mortality!(
                    deployed_diams_copy, dhw[ts, loc], depth_coeffs[loc], deployed_tols, grp
                )
                reef_state.deployed_dhw_tolerances[ts, loc, grp, 1] = deployed_new_mean
                update_deployed_sample!(
                    reef_state, ts, loc, grp, deployed_diams_copy[deployed_diams_copy .> 0.0f0]
                )
            end

            update_wild_sample!(reef_state, ts, loc, grp, _wasm_positive_copy(with_recruits))
        end

        total_covers = coral_cover(reef_state, ts - 1)
        cover_proportions = total_covers ./ reef_state.carrying_capacity

        any_above = false
        @inbounds for v in cover_proportions
            if v > 0.85f0
                any_above = true
                break
            end
        end
        if any_above
            @inbounds for grp in 1:n_grps
                apply_growth!(
                    reef_state,
                    grp,
                    inflection_points[grp],
                    reef_state.wild_population[ts, :, grp],
                    cover_proportions
                )
                total_covers = coral_cover(reef_state, ts)
                cover_proportions = total_covers ./ reef_state.carrying_capacity

                apply_growth!(
                    reef_state,
                    grp,
                    inflection_points[grp],
                    reef_state.deployed_population[ts, :, grp],
                    cover_proportions
                )
                total_covers = coral_cover(reef_state, ts)
                cover_proportions = total_covers ./ reef_state.carrying_capacity
            end
        else
            @inbounds for grp in 1:n_grps
                apply_growth!(
                    reef_state,
                    grp,
                    inflection_points[grp],
                    reef_state.wild_population[ts, :, grp],
                    cover_proportions
                )
                apply_growth!(
                    reef_state,
                    grp,
                    inflection_points[grp],
                    reef_state.deployed_population[ts, :, grp],
                    cover_proportions
                )
            end
            total_covers = coral_cover(reef_state, ts)
        end

        total_covers = coral_cover(reef_state, ts)
        @inbounds for loc in 1:n_locs
            if total_covers[loc] > reef_state.carrying_capacity[loc]
                scale = sqrt(reef_state.carrying_capacity[loc] / total_covers[loc])
                scale *= 1.0f0 - 8.0f0 * eps(Float32)
                @inbounds for grp in 1:n_grps
                    reef_state.wild_population[ts, loc, grp] .*= scale
                    reef_state.deployed_population[ts, loc, grp] .*= scale
                end
            end
        end
    end

    return nothing
end

# ── _wasm_generate_dhw ────────────────────────────────────────────────────────
# Renamed from generate_example_dhw(n, m) to avoid overwriting the kwarg version.
# Uses all-default parameters; replaces range(; length=) kwarg with inline math.

function _wasm_generate_dhw(n_years::Int64, n_locations::Int64)::Matrix{Float32}
    warming_rate::Float32 = 0.15f0
    seasonal_amplitude::Float32 = 1.2f0
    dhw_threshold::Float32 = 4.0f0
    noise_amplitude::Float32 = 0.9f0
    rng = Random.default_rng()
    n_years_f = Float32(n_years - 1)

    dhw_data = zeros(Float32, n_years, n_locations)

    @inbounds for loc in 1:n_locations
        spatial_offset = rand(rng) * 0.8f0
        weeks_above_threshold = 0

        @inbounds for t in 1:n_years
            yr_f = Float32(t - 1)
            warming_trend = warming_rate * yr_f
            seasonal_scaling = 1.0f0 + 0.2f0 * (yr_f / n_years_f)
            seasonal_cycle =
                seasonal_amplitude * seasonal_scaling *
                sin(Float32(2.0 * pi) * Float32(t % 12) / 12.0f0)
            weather_scaling = 1.0f0 + 0.3f0 * (yr_f / n_years_f)
            weather_noise = randn(rng) * noise_amplitude * weather_scaling
            temp_anomaly = (
                warming_trend + seasonal_cycle + weather_noise + spatial_offset
            )
            prev_dhw = t > 1 ? @inbounds(dhw_data[t - 1, loc]) : 0.0f0

            if temp_anomaly > dhw_threshold
                weeks_above_threshold += 1
                dhw_accumulation = (temp_anomaly - dhw_threshold) / 4.0f0
                if weeks_above_threshold >= 2
                    acute_probability = min(0.2f0 * (1.0f0 + warming_trend), 0.4f0)
                    if rand(rng) < acute_probability
                        time_factor = yr_f / n_years_f
                        base_spike = 3.0f0 + 2.0f0 * time_factor
                        spike_magnitude = rand(rng) * base_spike + 2.0f0
                        dhw_accumulation += spike_magnitude
                    end
                end
                base_dhw = prev_dhw * 0.92f0
                raw_dhw = base_dhw + dhw_accumulation
                soft_cap = 20.0f0
                if raw_dhw > soft_cap
                    excess = raw_dhw - soft_cap
                    damping_factor = 1.0f0 / (1.0f0 + 0.3f0 * excess)
                    time_factor = yr_f / n_years_f
                    max_fluctuation = 4.0f0 + 2.0f0 * time_factor
                    fluctuation =
                        (rand(rng) - 0.5f0) * min(max_fluctuation, excess * 0.6f0)
                    dhw_data[t, loc] = soft_cap + (excess * damping_factor) + fluctuation
                else
                    dhw_data[t, loc] = raw_dhw
                end
            else
                weeks_above_threshold = 0
                dhw_data[t, loc] = max(0.0f0, prev_dhw * 0.7f0)
            end
        end

        n_extreme_events = floor(Int, n_years / 12)
        @inbounds for _ in 1:n_extreme_events
            event_time = rand(rng, 1:n_years)
            time_progress = Float32(event_time - 1) / n_years_f
            event_probability = time_progress * 1.8f0
            if rand(rng, Float32) < event_probability
                base_duration = 2:5
                extra_duration = rand(rng, 0:floor(Int, 3 * time_progress))
                event_duration = rand(rng, base_duration) + extra_duration
                base_magnitude = 8.0f0 + 17.0f0 * time_progress
                event_magnitude = rand(rng) * 5.0f0 + base_magnitude
                @inbounds for t in event_time:min(event_time + event_duration, n_years)
                    relative_pos = (t - event_time) / event_duration
                    if relative_pos <= 0.3f0
                        scaling = relative_pos / 0.3f0
                    elseif relative_pos >= 0.7f0
                        scaling = 1.0f0 - ((relative_pos - 0.7f0) / 0.3f0)
                    else
                        scaling = 1.0f0
                    end
                    dhw_value = event_magnitude * Float32(scaling)
                    dhw_data[t, loc] = max(dhw_data[t, loc], dhw_value)
                end
            end
        end
    end

    return dhw_data
end

# ── _wasm_init_coral_pop! ─────────────────────────────────────────────────────
# Renamed from initialize_coral_population!(reef) to avoid overwriting kwarg version.

function _wasm_init_coral_pop!(reef_state::ReefState)::Nothing
    n_locs = n_locations(reef_state)
    sample_size = ceil(Int64, maximum(reef_state.carrying_capacity) * 5)
    rng = Random.default_rng()
    for loc in 1:n_locs
        initialize_coral_population!(reef_state, loc, sample_size, rng)
    end
    return nothing
end

# ── _wasm_run_ensemble! ───────────────────────────────────────────────────────
# Renamed from run_ensemble!(reef, dhw, params) to avoid overwriting kwarg version.
# Uses 5-arg positional run_model! with baked-in defaults.

function _wasm_run_ensemble!(
    reef_state::ReefState,
    dhw::Matrix{Float32},
    ensemble_params::Matrix{Float64},
    deploy_dhw_tol::Float32
)
    n_ensemble = size(ensemble_params, 2)
    n_ts = n_timesteps(reef_state)
    n_locs = n_locations(reef_state)
    n_grps = n_groups(reef_state)
    rng = Random.default_rng()

    ec, egc, ejc, ewdt = _alloc_ensemble_results(n_ts, n_locs, n_grps, n_ensemble)

    for i in 1:n_ensemble
        params_i = ensemble_params[:, i]
        set_population!(reef_state, params_i; rng=rng)
        run_model!(reef_state, dhw, 0.06f0, 0.3f0, deploy_dhw_tol, rng)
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

# ── _wasm_set_population! ─────────────────────────────────────────────────
# The game's one-year-per-turn path: set the initial population from an
# ensemble-params column with ensemble-supplied tolerance means/stds. Fully
# positional (no kwcall, no `length(x)` length-dispatch: the game only ever
# uses the plain per-group case) — the keyword set_population! in
# interface.jl stays the general-purpose native entry point.

function _wasm_set_population!(
    reef_state::ReefState,
    x::Vector{Float64},
    tol_mean::Vector{Float32},
    tol_std::Vector{Float32},
    rng::AbstractRNG
)::Nothing
    n_grps = n_groups(reef_state)
    pop_density = x[1]
    total_initial_pop = ceil(
        Int64, floor(Int64, pop_density) * reef_state.carrying_capacity[1]
    )
    proportions = Float32.(x[2:(1 + n_grps)])
    return initialize_coral_population!(
        reef_state, 1, total_initial_pop;
        group_proportions=proportions, init_dhw_tol_mean=tol_mean,
        init_dhw_tol_std=tol_std, rng=rng
    )
end

# ── _wasm_update_coral_tolerances! ─────────────────────────────────────────
# 8-positional form of update_coral_tolerances! used by the wasm step path:
# caller supplies has_deployments AND the founder tolerance std (the bundled
# 7-arg overload silently substitutes the bundled default founder std).

function _wasm_update_coral_tolerances!(
    reef_state::ReefState,
    ts::Int64,
    loc::Int64,
    grp::Int64,
    n_recruits::Int64,
    h_sq::Float32,
    has_deployed::Bool,
    founder_std::Vector{Float32}
)::Nothing
    if !has_deployed
        return _update_coral_tolerances_wild_only!(
            reef_state, ts, loc, grp, n_recruits, h_sq;
            founder_dhw_tol_std=founder_std
        )
    end
    ts2 = ts - 2
    if ts2 <= 0
        ts2 = 1
    end
    ts1 = ts - 1
    if ts1 <= 0
        ts1 = 1
    end
    wild_mean_t2 = @inbounds reef_state.wild_dhw_tolerances[ts2, loc, grp, 1]
    deployed_mean_t2 = @inbounds reef_state.deployed_dhw_tolerances[ts2, loc, grp, 1]
    wild_prop_t2, deployed_prop_t2 = calculate_inheritance_proportions(
        reef_state, ts2, loc, grp
    )
    prev_mean_mixed = (wild_mean_t2 * wild_prop_t2) + (deployed_mean_t2 * deployed_prop_t2)
    wild_mean_t1 = @inbounds reef_state.wild_dhw_tolerances[ts1, loc, grp, 1]
    deployed_mean_t1 = @inbounds reef_state.deployed_dhw_tolerances[ts1, loc, grp, 1]
    wild_prop_t1, deployed_prop_t1 = calculate_inheritance_proportions(
        reef_state, ts1, loc, grp
    )
    mean_mixed = (wild_mean_t1 * wild_prop_t1) + (deployed_mean_t1 * deployed_prop_t1)
    recruit_mean = breeders(prev_mean_mixed, mean_mixed, h_sq)
    mature_size = mature_size_threshold(grp)
    wild_pop_t1 = @inbounds reef_state.wild_population[ts1, loc, grp]
    deployed_pop_t1 = @inbounds reef_state.deployed_population[ts1, loc, grp]
    n_existing_mature =
        count(wild_pop_t1 .>= mature_size) + count(deployed_pop_t1 .>= mature_size)
    prop = n_recruits / (n_recruits + n_existing_mature)
    new_grp_mean = Float32((recruit_mean * prop) + (mean_mixed * (1.0 - prop)))
    update_dhw_tol_mean!(reef_state, ts, loc, grp, new_grp_mean)

    std_prev = @inbounds reef_state.wild_dhw_tolerances[ts1, loc, grp, 2]
    founder_std_grp = @inbounds founder_std[grp]
    new_grp_std = Float32((founder_std_grp * prop) + (std_prev * (1.0 - prop)))
    return update_dhw_tol_std!(reef_state, ts, loc, grp, new_grp_std)
end

# ── _wasm_step! ─────────────────────────────────────────────────────────
# Trim-safe, positional advance of one timestep for the game loop
# (one call == one simulated year). Structurally the 6-arg `run_model!`
# body below — every internal call positional — plus the carried
# per-step parameters of `StepState` (step.jl) passed explicitly. The
# caller owns the step counter (`ts`); the reef's timestep arrays are
# written at slot `ts`. `recruits` is the mutable per-(loc, grp) cache
# (rows cleared each call, repopulated on settlement); `has_deployed`
# tracks whether any deployed corals exist yet.

function _wasm_step!(
    reef_state::ReefState,
    dhw::Matrix{Float32},
    ts::Int64,
    recruits::Matrix{Vector{Float32}},
    has_deployed::Bool,
    recruits_rate::Float32,
    self_seed_rate::Float32,
    deploy_dhw_tol::Float32,
    h_sq::Float32,
    tol_std::Vector{Float32},
    rng::AbstractRNG
)::Nothing
    n_locs::Int64 = n_locations(reef_state)
    n_grps::Int64 = n_groups(reef_state)

    if ts == 1
        # ── Deployment at ts=1 (outplanted corals are mature and can
        # reproduce immediately), then initial bleaching + survival. No
        # growth at ts=1: growth reads the prior year's cover.
        @inbounds for loc in 1:n_locs, grp in 1:n_grps
            if reef_state.deployment_times[1, loc, grp] > 0
                n_deploy_1 = Int64(reef_state.deployment_times[1, loc, grp])
                deploy_corals!(reef_state, 1, loc, n_deploy_1, grp, rng)
                has_deployed = true
                reef_state.deployed_dhw_tolerances[1, loc, grp, 1] =
                    deploy_dhw_tol > 0.0f0 ? deploy_dhw_tol : reef_state.wild_dhw_tolerances[1, loc, grp, 1]
            end
        end

        depth_coeffs = depth_coefficient.(reef_state.depths)
        pop_capacity = length(reef_state._pop_buffer)
        @inbounds for loc in 1:n_locs, grp in 1:n_grps
            with_recruits = wild_with_recruits(
                reef_state, 1, loc, grp, recruits[loc, grp], pop_capacity
            )

            tols = @inbounds Vector{Float32}([
                reef_state.wild_dhw_tolerances[1, loc, grp, 1],
                reef_state.wild_dhw_tolerances[1, loc, grp, 2]
            ])
            new_mean, new_std, _area_lost = bleaching_mortality!(
                with_recruits, dhw[1, loc], depth_coeffs[loc], tols, grp
            )
            reef_state.wild_dhw_tolerances[1, loc, grp, 1] = new_mean
            reef_state.wild_dhw_tolerances[1, loc, grp, 2] = new_std

            apply_survival!(reef_state, grp, with_recruits, rng)

            deployed_diams = deployed_population(reef_state, 1, loc, grp)
            if !isempty(deployed_diams)
                deployed_diams_copy = copy(deployed_diams)
                deployed_tols = Vector{Float32}([
                    reef_state.deployed_dhw_tolerances[1, loc, grp, 1],
                    reef_state.wild_dhw_tolerances[1, loc, grp, 2]
                ])
                deployed_new_mean, _d_std, _d_lost = bleaching_mortality!(
                    deployed_diams_copy, dhw[1, loc], depth_coeffs[loc], deployed_tols, grp
                )
                reef_state.deployed_dhw_tolerances[1, loc, grp, 1] = deployed_new_mean
                apply_survival!(reef_state, grp, deployed_diams_copy, rng)
                update_deployed_sample!(
                    reef_state, 1, loc, grp, compact_positive!(deployed_diams_copy)
                )
            end

            update_wild_sample!(reef_state, 1, loc, grp, compact_positive!(with_recruits))
        end
        return nothing
    end

    # ── ts > 1: settlement + tolerance update, deployment blending,
    # mortality, growth, carrying-capacity rescale. Mirrors run_model!'s
    # ts-loop body.
    prev_ts = ts - 1
    carrying_cap = reef_state.carrying_capacity
    total_possible_colonies = carrying_cap .* reef_state.density
    depth_coeffs = depth_coefficient.(reef_state.depths)
    inflection_points = growth_inflection_point(n_grps)
    maturity_thresholds = mature_size_thresholds(n_grps)
    pop_capacity = length(reef_state._pop_buffer)

    @inbounds for i in eachindex(recruits)
        empty!(recruits[i])
    end

    total_covers::Vector{Float32} = coral_cover(reef_state, prev_ts)

    @inbounds for loc in 1:n_locs, grp in 1:n_grps
        prod = larval_production(reef_state, maturity_thresholds, prev_ts, loc, grp)
        prod = prod * self_seed_rate * recruits_rate

        all_pop = total_population(reef_state, prev_ts, loc)
        if all_pop < total_possible_colonies[loc]
            available_space = max(carrying_cap[loc] - total_covers[loc], 0.0)
            prod = (prod / carrying_cap[loc]) * available_space
            settlement_prop = min.((available_space * 50), prod)
            n_loc_recruits = floor(Int64, settlement_prop)
        else
            n_loc_recruits = 0
        end

        if n_loc_recruits > 0
            recruits[loc, grp] = rand_truncated_normal(
                rng, 1.5f0, 0.2f0, 0.5f0, 2.5f0, n_loc_recruits
            )
            _wasm_update_coral_tolerances!(
                reef_state, ts, loc, grp, n_loc_recruits, h_sq, has_deployed, tol_std
            )
        else
            # No recruits: carry the previous tolerance forward unchanged
            reef_state.wild_dhw_tolerances[ts, loc, grp, 1] =
                reef_state.wild_dhw_tolerances[prev_ts, loc, grp, 1]
            reef_state.wild_dhw_tolerances[ts, loc, grp, 2] =
                reef_state.wild_dhw_tolerances[prev_ts, loc, grp, 2]
        end

        # Deployment blending: the mean carries forward; new deployments mix in
        if reef_state.deployment_times[ts, loc, grp] > 0
            n_deploy = Int64(reef_state.deployment_times[ts, loc, grp])
            n_existing = length(deployed_population(reef_state, prev_ts, loc, grp))
            reef_state.deployed_dhw_tolerances[ts, loc, grp, 1] =
                reef_state.deployed_dhw_tolerances[prev_ts, loc, grp, 1]
            if n_deploy > 0
                new_deploy_mean = deploy_dhw_tol > 0.0f0 ? deploy_dhw_tol : reef_state.wild_dhw_tolerances[ts, loc, grp, 1]
                total_n = n_deploy + n_existing
                if total_n > 0
                    reef_state.deployed_dhw_tolerances[ts, loc, grp, 1] = Float32(
                        (new_deploy_mean * n_deploy +
                         reef_state.deployed_dhw_tolerances[prev_ts, loc, grp, 1] * n_existing) /
                        total_n
                    )
                else
                    reef_state.deployed_dhw_tolerances[ts, loc, grp, 1] = new_deploy_mean
                end
            end
            deploy_corals!(reef_state, ts, loc, n_deploy, grp, rng)
            has_deployed = true
        else
            reef_state.deployed_dhw_tolerances[ts, loc, grp, 1] =
                reef_state.deployed_dhw_tolerances[prev_ts, loc, grp, 1]
        end
    end

    # ── Mortality: bleaching then background, wild and deployed pools
    @inbounds for loc in 1:n_locs, grp in 1:n_grps
        with_recruits = wild_with_recruits(
            reef_state, prev_ts, loc, grp, recruits[loc, grp], pop_capacity
        )

        tols = @inbounds Vector{Float32}([
            reef_state.wild_dhw_tolerances[ts, loc, grp, 1],
            reef_state.wild_dhw_tolerances[ts, loc, grp, 2]
        ])
        new_mean, new_std, _area_lost = bleaching_mortality!(
            with_recruits, dhw[ts, loc], depth_coeffs[loc], tols, grp
        )
        reef_state.wild_dhw_tolerances[ts, loc, grp, 1] = new_mean
        reef_state.wild_dhw_tolerances[ts, loc, grp, 2] = new_std

        apply_survival!(reef_state, grp, with_recruits, rng)

        prev_deployed_diams = deployed_population(reef_state, prev_ts, loc, grp)
        fresh_deployed_diams = deployed_population(reef_state, ts, loc, grp)
        if !isempty(prev_deployed_diams) || !isempty(fresh_deployed_diams)
            deployed_diams_copy = vcat(prev_deployed_diams, fresh_deployed_diams)
            deployed_tols = Vector{Float32}([
                reef_state.deployed_dhw_tolerances[ts, loc, grp, 1],
                reef_state.wild_dhw_tolerances[ts, loc, grp, 2]
            ])
            deployed_new_mean, _d_std, _d_lost = bleaching_mortality!(
                deployed_diams_copy, dhw[ts, loc], depth_coeffs[loc], deployed_tols, grp
            )
            reef_state.deployed_dhw_tolerances[ts, loc, grp, 1] = deployed_new_mean
            apply_survival!(reef_state, grp, deployed_diams_copy, rng)
            update_deployed_sample!(
                reef_state, ts, loc, grp, compact_positive!(deployed_diams_copy)
            )
        end

        update_wild_sample!(reef_state, ts, loc, grp, compact_positive!(with_recruits))
    end

    # ── Growth + carrying-capacity rescale
    total_covers = coral_cover(reef_state, ts)
    cover_proportions = total_covers ./ carrying_cap

    any_above = false
    @inbounds for v in cover_proportions
        if v > 0.85f0
            any_above = true
            break
        end
    end
    if any_above
        # Near-capacity: refresh cover proportions after each group so
        # fast-growing groups consume space before slower ones.
        @inbounds for grp in 1:n_grps
            apply_growth!(
                reef_state, grp, inflection_points[grp],
                reef_state.wild_population[ts, :, grp], cover_proportions
            )
            total_covers = coral_cover(reef_state, ts)
            cover_proportions = total_covers ./ carrying_cap

            apply_growth!(
                reef_state, grp, inflection_points[grp],
                reef_state.deployed_population[ts, :, grp], cover_proportions
            )
            total_covers = coral_cover(reef_state, ts)
            cover_proportions = total_covers ./ carrying_cap
        end
    else
        @inbounds for grp in 1:n_grps
            apply_growth!(
                reef_state, grp, inflection_points[grp],
                reef_state.wild_population[ts, :, grp], cover_proportions
            )
            apply_growth!(
                reef_state, grp, inflection_points[grp],
                reef_state.deployed_population[ts, :, grp], cover_proportions
            )
        end
    end

    # Sigmoid space_constraint can still allow small within-step overshoot:
    # scale diameters at any location that exceeded K (cover ∝ d², so scale
    # d by sqrt(K/C)); the margin absorbs Float32 summation rounding.
    total_covers = coral_cover(reef_state, ts)
    @inbounds for loc in 1:n_locs
        if total_covers[loc] > carrying_cap[loc]
            scale = sqrt(carrying_cap[loc] / total_covers[loc])
            scale *= 1.0f0 - 8.0f0 * eps(Float32)
            @inbounds for grp in 1:n_grps
                reef_state.wild_population[ts, loc, grp] .*= scale
                reef_state.deployed_population[ts, loc, grp] .*= scale
            end
        end
    end

    return nothing
end
