"""
    run_model!(
        reef_state::ReefState,
        env_conditions::DimArray;
        recruits=0.06f0,
        self_seed=0.3f0,
        rng::AbstractRNG=Random.GLOBAL_RNG
    )::Nothing

Advance the reef simulation forward in time, writing results into `reef_state`
in-place. The state is reset to its timestep-1 population before the run begins,
so calling `run_model!` a second time on the same object produces a fresh result.

`env_conditions` must be a 3D `DimArray` with axes
`(Dim{:timestep}, Dim{:location}, Dim{:variable})` containing at minimum a
`:dhw` variable slice. This is the format returned by both
`generate_example_environment` and `generate_environment`.

# Arguments
- `reef_state` : Pre-initialised `ReefState`. Modified in-place; the caller's
  object contains the full time series after this call returns.
- `env_conditions` : Environmental forcing data. Must cover the same number of
  timesteps and locations as `reef_state`.
- `recruits` : Fraction of local larval production that successfully recruits to
  the reef each timestep (default: `0.06`).
- `self_seed` : Fraction of recruitment attributed to self-seeding from the
  local population (default: `0.3`).
- `h²` : Narrow-sense heritability applied by the breeder's equation to each
  recruit cohort's tolerance (default: `0.3`).
- `rng` : Random number generator. Use `Random.default_rng()` for standard
    runs (default: `Random.GLOBAL_RNG`).

# Returns
`Nothing`

# See Also
[`initialize_reef`](@ref), [`initialize_coral_population!`](@ref),
[`run_model`](@ref), [`coral_cover`](@ref)
"""
function run_model!(
    reef_state::ReefState,
    env_conditions::DimArray;
    recruits=0.06f0,
    self_seed=0.3f0,
    deploy_dhw_tol::Float32=0.0f0,
    founder_dhw_tol_std::Vector{Float32}=founder_dhw_tolerance_std(),
    h²::Float32=0.3f0,
    rng::AbstractRNG=Random.GLOBAL_RNG
)::Nothing
    dhw = Matrix{Float32}(env_conditions[:, :, At(:dhw)].data)
    return run_model!(
        reef_state, dhw;
        recruits=recruits, self_seed=self_seed, deploy_dhw_tol=deploy_dhw_tol,
        founder_dhw_tol_std=founder_dhw_tol_std, h²=h², rng=rng
    )
end

function run_model!(
    reef_state::ReefState,
    dhw::Matrix{Float32};
    recruits=0.06f0,
    self_seed=0.3f0,
    deploy_dhw_tol::Float32=0.0f0,
    founder_dhw_tol_std::Vector{Float32}=founder_dhw_tolerance_std(),
    h²::Float32=0.3f0,
    rng::AbstractRNG=Random.GLOBAL_RNG
)::Nothing
    reset!(reef_state)

    timesteps::UnitRange{Int64} = 1:n_timesteps(reef_state)
    n_locs::Int64 = n_locations(reef_state)
    n_grps::Int64 = n_groups(reef_state)

    # Assumed proportion of larvae contributing to coral recruitment
    recruitment_proportion = recruits
    self_seeding_proportion = self_seed

    # Deployment per group
    # Assuming a 200m study area, this comes to ~7 deployments per m²
    # which is relatively high deployment density
    # (n * n_grps) / area
    # (280 * 5) / 200 = 7
    n_deploy = 0
    recruit_μ = 1.5f0
    recruit_σ = 0.2f0

    # Convenience var
    carrying_cap = reef_state.carrying_capacity
    total_possible_colonies = carrying_cap .* reef_state.density

    # Group modifiers that adjusts when growth slows down as it approaches a
    # proportionate limit relative to available space
    inflection_points = growth_inflection_point()
    maturity_thresholds = mature_size_thresholds()

    recruits = Matrix{Vector{Float32}}(undef, n_locs, n_grps)
    for i in eachindex(recruits)
        recruits[i] = Float32[]
    end
    depth_coeffs = depth_coefficient.(reef_state.depths)
    pop_capacity = length(reef_state._pop_buffer)

    # Clear any existing results
    reset!(reef_state)

    # Tracks whether any deployed corals exist yet (equivalent to the previous per-call
    # `!all(iszero, deployed_population)` scan, without the O(N) cost). Set to true
    # whenever `deploy_corals!` is called below.
    has_deployments = false

    # Deploy scheduled corals at ts = 1 (outplanted corals are mature and can
    # reproduce immediately). Must happen before the mortality pass below so
    # deployed_population[1,...] exists for it to act on.
    for loc in 1:n_locs, grp in 1:n_grps
        if reef_state.deployment_times[1, loc, grp] > 0
            n_deploy = Int64(reef_state.deployment_times[1, loc, grp])
            deploy_corals!(reef_state, 1, loc, n_deploy, grp; rng=rng)
            has_deployments = true
            new_mean = reef_state.wild_dhw_tolerances[1, loc, grp, 1] + deploy_dhw_tol
            reef_state.deployed_dhw_tolerances[1, loc, grp, 1] = new_mean
        end
    end

    # Apply initial bleaching mortality (for ts = 1)
    # TODO: Abstract into separate callable method
    for loc in 1:n_locs, grp in 1:n_grps
        # Diameters for entire population including recruits
        with_recruits = wild_with_recruits(
            reef_state, 1, loc, grp, recruits[loc, grp], pop_capacity
        )

        # Order of events: recruitment -> bleaching mortality (S_E) ->
        # background mortality (S_B) -> growth.

        # Bleaching mortality — Vector{Float32} copy avoids SubArray (WasmTarget incompatible)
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

        # Background mortality (applied after bleaching)
        # TODO: apply location specific survival scaler
        apply_survival!(reef_state, grp, with_recruits, rng)

        # Deployed-population bleaching mortality — separate pool, separate
        # tolerance stats (σ shared with wild; only the mean differs).
        deployed_diams = deployed_population(reef_state, 1, loc, grp)
        if !isempty(deployed_diams)
            deployed_diams_copy = copy(deployed_diams)
            deployed_tols = Vector{Float32}([
                reef_state.deployed_dhw_tolerances[1, loc, grp, 1],
                reef_state.wild_dhw_tolerances[1, loc, grp, 2]
            ])

            deployed_new_mean, _deployed_new_std, _deployed_area_lost = bleaching_mortality!(
                deployed_diams_copy, dhw[1, loc], depth_coeffs[loc], deployed_tols, grp
            )
            reef_state.deployed_dhw_tolerances[1, loc, grp, 1] = deployed_new_mean

            # Background mortality (applied after bleaching)
            apply_survival!(reef_state, grp, deployed_diams_copy, rng)
            update_deployed_sample!(
                reef_state, 1, loc, grp, compact_positive!(deployed_diams_copy)
            )
        end

        # Cyclone mortality
        # cyclone_probs = cyclone_mortality_prob.(p_sample, [cyclone_cat])
        # total_probs = cyclone_probs  # TODO: Add other probabilities
        # survivors_mask = rand(length(p_sample)) .> total_probs

        update_wild_sample!(reef_state, 1, loc, grp, compact_positive!(with_recruits))
    end

    recruits = Matrix{Vector{Float32}}(undef, n_locs, n_grps)  # Create cache
    for i in eachindex(recruits)
        recruits[i] = Float32[]
    end

    # TODO: Refactor into `run_timestep()`
    for ts in timesteps[2:end]
        prev_ts = ts - 1

        # Used to determine available space, which affects settlement rate, etc.
        total_covers::Vector{Float32} = coral_cover(reef_state, prev_ts)

        # Reset cache
        for i in eachindex(recruits)
            empty!(recruits[i])
        end

        for loc in 1:n_locs, grp in 1:n_grps
            # Some recruitment happens
            # Calculate across all locations and groups for time `ts`...

            # Scale recruitment by cover proportion
            prod = larval_production(reef_state, maturity_thresholds, prev_ts, loc, grp)
            prod = prod * self_seeding_proportion * recruitment_proportion

            # Only allow recruitment if density threshold has not been reached
            # Note this is natural recruitment. Deployments are handled separately.
            all_pop = total_population(reef_state, prev_ts, loc)
            avail_d_for_recruitment = all_pop < total_possible_colonies[loc]
            if avail_d_for_recruitment
                available_space = max(carrying_cap[loc] - total_covers[loc], 0.0)
                prod = (prod / reef_state.carrying_capacity[loc]) * available_space
                # n% of produced larvae arrive and a proportion (based on available area)
                # of these can settle
                settlement_prop = min.(
                    (available_space * 50),
                    prod
                )
                n_loc_recruits = floor(Int64, settlement_prop)
            else
                n_loc_recruits = 0
            end

            if n_loc_recruits > 0
                # Only selection changes tolerance
                recruits[loc, grp] = rand_truncated_normal(
                    rng, recruit_μ, recruit_σ, 0.5f0, 2.5f0, n_loc_recruits
                )
                update_coral_tolerances!(
                    reef_state, ts, loc, grp, n_loc_recruits;
                    h²=h², founder_dhw_tol_std=founder_dhw_tol_std,
                    has_deployments=has_deployments
                )
            else
                # Copy previous tolerance when no recruits (no Breeder's equation applied)
                reef_state.wild_dhw_tolerances[ts, loc, grp, 1] = reef_state.wild_dhw_tolerances[
                    prev_ts, loc, grp, 1
                ]
                reef_state.wild_dhw_tolerances[ts, loc, grp, 2] = reef_state.wild_dhw_tolerances[
                    prev_ts, loc, grp, 2
                ]
            end

            # Deployment and natural recruitment are independent processes —
            # the deployed cohort's mean always carries forward, regardless of
            # whether wild recruitment happened this timestep. Blended below
            # if a new deployment lands at this exact (ts, loc, grp).
            reef_state.deployed_dhw_tolerances[ts, loc, grp, 1] = reef_state.deployed_dhw_tolerances[
                prev_ts, loc, grp, 1
            ]

            # Deploy scheduled corals (outplanted corals are mature and can reproduce immediately)
            if reef_state.deployment_times[ts, loc, grp] > 0
                n_deploy = Int64(reef_state.deployment_times[ts, loc, grp])
                n_existing = length(deployed_population(reef_state, prev_ts, loc, grp))
                new_deploy_mean = reef_state.wild_dhw_tolerances[ts, loc, grp, 1] + deploy_dhw_tol
                deploy_corals!(reef_state, ts, loc, n_deploy, grp; rng=rng)
                has_deployments = true
                # Population-size-weighted blend with the surviving deployed
                # cohort (mirrors update_coral_tolerances!'s recruit-mixing
                # pattern) — a plain overwrite would discard any adaptive
                # gain the existing cohort accrued via selection since it
                # was deployed.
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

        # cyclone_cats = dhw_cyclone[ts, :]

        # Mortality occurs
        for loc in 1:n_locs, grp in 1:n_grps
            # Diameters for entire population including recruits
            with_recruits = wild_with_recruits(
                reef_state, prev_ts, loc, grp, recruits[loc, grp], pop_capacity
            )

            # Order of events: recruitment -> bleaching mortality (S_E) ->
            # background mortality (S_B) -> growth.

            # Bleaching mortality — Vector{Float32} copy avoids SubArray (WasmTarget incompatible)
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

            # Background mortality (applied after bleaching)
            # TODO: apply location specific survival scaler
            apply_survival!(reef_state, grp, with_recruits, rng)

            # Deployed-population bleaching mortality — separate pool,
            # separate tolerance stats (σ shared with wild; only the mean
            # differs). Merge in any cohort deployed at this exact `ts`
            # (written by deploy_corals! above, into deployed_population[ts,...])
            # alongside the surviving cohort carried forward from prev_ts —
            # a plain overwrite here would silently discard whichever cohort
            # wasn't read last. Guarded by isempty so runs with no
            # deployments configured never pay this cost.
            prev_deployed_diams = deployed_population(reef_state, prev_ts, loc, grp)
            fresh_deployed_diams = deployed_population(reef_state, ts, loc, grp)
            if !isempty(prev_deployed_diams) || !isempty(fresh_deployed_diams)
                deployed_diams_copy = vcat(prev_deployed_diams, fresh_deployed_diams)
                deployed_tols = Vector{Float32}([
                    reef_state.deployed_dhw_tolerances[ts, loc, grp, 1],
                    reef_state.wild_dhw_tolerances[ts, loc, grp, 2]
                ])

                deployed_new_mean, _deployed_new_std, _deployed_area_lost = bleaching_mortality!(
                    deployed_diams_copy, dhw[ts, loc], depth_coeffs[loc], deployed_tols, grp
                )

                reef_state.deployed_dhw_tolerances[ts, loc, grp, 1] = deployed_new_mean

                # Background mortality (applied after bleaching)
                apply_survival!(reef_state, grp, deployed_diams_copy, rng)
                update_deployed_sample!(
                    reef_state, ts, loc, grp, compact_positive!(deployed_diams_copy)
                )
            end

            # Cyclone mortality
            # cyclone_probs = cyclone_mortality_prob.(p_sample, [cyclone_cat])
            # total_probs = cyclone_probs  # TODO: Add other probabilities
            # survivors_mask = rand(length(p_sample)) .> total_probs

            update_wild_sample!(reef_state, ts, loc, grp, compact_positive!(with_recruits))
        end

        # Take snapshot of cover prior to growth
        total_covers = coral_cover(reef_state, ts - 1)
        cover_proportions = total_covers ./ reef_state.carrying_capacity

        # Survivers grow...
        # If any location is near capacity, refresh cover_proportions after each group
        # so that fast-growing groups (processed first, 1→5: Acropora → massives) consume
        # space before slower groups — preventing within-timestep overshoot.
        if any(>(0.85f0), cover_proportions)
            for grp in 1:n_grps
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
            for grp in 1:n_grps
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

        # The sigmoid space_constraint can still allow small within-step overshoot.
        # Proportionally scale down diameters at any location that exceeded K,
        # preserving the relative size structure (cover ∝ d², so scale d by √(K/C)).
        # A small conservative margin (8 ulps) on the scale factor absorbs Float32
        # summation rounding that would otherwise leave recomputed cover 1 ulp above K.
        total_covers = coral_cover(reef_state, ts)
        for loc in 1:n_locs
            if total_covers[loc] > reef_state.carrying_capacity[loc]
                scale = sqrt(reef_state.carrying_capacity[loc] / total_covers[loc])
                scale *= 1.0f0 - 8.0f0 * eps(Float32)
                for grp in 1:n_grps
                    reef_state.wild_population[ts, loc, grp] .*= scale
                    reef_state.deployed_population[ts, loc, grp] .*= scale
                end
            end
        end
    end

    return nothing
end

"""
    run_model(;
        n_ts=75,
        n_locs=100,
        with_dhw=true,
        area=100.0,
        pop_density=15.0,
        growth_models=growth_models,
        survival_models=survival_models
    )::Tuple{ReefState, DimArray}

Convenience wrapper that allocates a reef, seeds its population, generates
synthetic environmental conditions, and returns the completed simulation results.

Internally calls `initialize_reef`, `initialize_coral_population!`,
`generate_example_environment`, and `run_model!` in sequence using the supplied
keyword arguments.

# Arguments
- `n_ts` : Number of annual time steps (default: `75`).
- `n_locs` : Number of reef locations (default: `100`).
- `with_dhw` : Whether to generate DHW thermal forcing. Pass `false` to run
  with zero thermal stress (default: `true`).
- `area` : Reef area in m^2 used for carrying capacity (default: `100.0`).
- `pop_density` : Initial colony density in colonies per m^2 used to size the
  starting population (default: `15.0`).
- `growth_models` : Fitted growth model collection (default: package-level
  offshore-north models).
- `survival_models` : Fitted survival model collection (default: package-level
  offshore-north models).

# Returns
`Tuple{ReefState, DimArray}` : The completed reef state containing the full
time series and the environmental conditions used for the run.

# See Also
[`run_model!`](@ref), [`initialize_reef`](@ref),
[`generate_example_environment`](@ref)
"""
function run_model(;
    n_ts=75, n_locs=100, with_dhw=true, area=100.0, pop_density=15.0,
    growth_models=growth_models, survival_models=survival_models
)
    sample_size = ceil(Int64, area * pop_density) * 2
    reef_state = initialize_reef(;
        n_timesteps=n_ts,
        n_locs=n_locs,
        area=area,
        density=pop_density,
        sample_size=sample_size,
        growth_models=growth_models,
        survival_models=survival_models
    )
    initialize_coral_population!(reef_state)
    env_template = generate_example_environment(n_ts, n_locs; with_dhw=with_dhw)

    run_model!(reef_state, env_template)

    return reef_state, env_template
end
