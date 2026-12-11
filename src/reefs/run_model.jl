# Optional forced juvenile state (data assimilation / diagnostic runs). `nothing` leaves the original path untouched.
_check_forced_juveniles(::Nothing, n_ts::Int, n_locs::Int, n_grps::Int) = nothing
function _check_forced_juveniles(m::AbstractMatrix{<:Integer}, n_ts::Int, n_locs::Int, n_grps::Int)
    n_locs == 1 || throw(ArgumentError("forced_juveniles supports a single location only"))
    size(m) == (n_ts, n_grps) ||
        throw(DimensionMismatch("forced_juveniles must be (n_timesteps, n_groups)"))
    all(>=(0), m) || throw(ArgumentError("forced_juveniles must be non-negative counts"))
    return nothing
end

_check_forced_juvenile_log(::Nothing, _, ::Int, ::Int) = nothing
function _check_forced_juvenile_log(log::AbstractArray{<:Integer,3}, forced, n_ts::Int, n_grps::Int)
    isnothing(forced) && throw(ArgumentError("forced_juvenile_log requires forced_juveniles"))
    size(log) == (n_ts, n_grps, 2) ||
        throw(DimensionMismatch("forced_juvenile_log must be (n_timesteps, n_groups, 2)"))
    return nothing
end

"""
Set the number of wild colonies with diameter < `max_diameter` to exactly `target`: surplus colonies are removed at
random; a shortfall is filled with new colonies drawn from the recruit size distribution (truncated normal,
which must lie below `max_diameter`). Wild dhw tolerance statistics are left as carried forward.
Returns `(added, removed)` colony counts.
"""
function _top_up_juveniles!(
    reef_state::ReefState, ts::Int, loc::Int, grp::Int, target::Int, max_diameter::Float32,
    recruit_μ::Float32, recruit_σ::Float32, rng::AbstractRNG
)::NTuple{2,Int}
    pop = reef_state.wild_population[ts, loc, grp]
    juvenile_idx = findall(<(max_diameter), pop)
    n_juv = length(juvenile_idx)
    added = 0
    removed = 0
    if n_juv > target
        Random.shuffle!(rng, juvenile_idx)
        keep = trues(length(pop))
        for k in 1:(n_juv - target)
            keep[juvenile_idx[k]] = false
        end
        reef_state.wild_population[ts, loc, grp] = pop[keep]
        removed = n_juv - target
    elseif n_juv < target
        new_colonies = rand_truncated_normal(rng, recruit_μ, recruit_σ, 0.5f0, 2.5f0, target - n_juv)
        reef_state.wild_population[ts, loc, grp] = vcat(pop, new_colonies)
        added = target - n_juv
    end
    return (added, removed)
end

# Per-group lookup for the recruitment fraction: scalars apply to all groups.
_group_recruitment(x::AbstractVector, grp::Integer) = @inbounds x[grp]
_group_recruitment(x, ::Integer) = x

"""
    ToleranceDamageMultiplier(n_locs, n_grps; floor_value, hold_years, recovery_years, lag_years, hold_exponent)

State-dependent larval-supply multiplier for `run_model!` (keyword `recruit_multiplier`): a regional heat disturbance whose
severity is judged against each group's CURRENT thermal tolerance, `reef_state.wild_dhw_tolerances[:, loc, grp, 1]` (the mean),
which bleaching selection and recruitment update during the run. No fitted parameters.

Per location and group the state is `damage` D in `[0, 1 - floor_value]` (the multiplier is `1 - D`) and `hold_left`.
The DHW of year `e = ts - lag_years` acts at `ts` (the event's onset), as the DHW actually experienced, `dhw * depth_coeff`,
against the tolerance in force before that event, `wild_dhw_tolerances[max(e - 1, 1), loc, grp, 1]`:
`s = min(1, experienced / tolerance)`, event damage `d = (1 - floor_value) * s`. Each timestep, in this order:
  1. a remaining hold counts down; when none remains, damage falls by `(1 - floor_value) / (recovery_years - hold_years + 1)`
     (fixed rate, independent of severity);
  2. if the event is STRONGER than the damage still remaining (`d > D`), the hold becomes at least
     `max(1, round(hold_years * s^hold_exponent))` years; a weaker event leaves the hold as is, so it only delays recovery;
  3. damage accumulates, `D <- min(1 - floor_value, D + d)`.
A full-strength event (`s = 1`) gives `floor_value` for `hold_years` years from onset and a linear ramp to 1 at
`recovery_years` after onset. The value at `ts` uses only information from timesteps `<= ts - lag_years`.
Plain `Float64` arrays and loops (juliac --trim=safe compatible).
"""
struct ToleranceDamageMultiplier
    floor_value::Float64
    hold_years::Int
    recovery_years::Int
    lag_years::Int
    hold_exponent::Float64
    damage::Matrix{Float64}
    hold_left::Matrix{Int}
end

function ToleranceDamageMultiplier(
    n_locs::Integer, n_grps::Integer;
    floor_value::Real, hold_years::Integer, recovery_years::Integer, lag_years::Integer,
    hold_exponent::Real=1.0
)
    0 <= floor_value <= 1 || throw(ArgumentError("floor_value must be in [0, 1]"))
    hold_years >= 1 || throw(ArgumentError("hold_years must be at least 1"))
    recovery_years >= hold_years || throw(ArgumentError("recovery_years must be >= hold_years"))
    lag_years >= 0 || throw(ArgumentError("lag_years must be non-negative"))
    hold_exponent > 0 || throw(ArgumentError("hold_exponent must be positive"))
    return ToleranceDamageMultiplier(
        Float64(floor_value), Int(hold_years), Int(recovery_years), Int(lag_years), Float64(hold_exponent),
        zeros(Float64, n_locs, n_grps), zeros(Int, n_locs, n_grps)
    )
end

# One year for one location and group. `has_event` is false before the first forced year. Returns the multiplier.
function _damage_step!(
    m::ToleranceDamageMultiplier, loc::Int, grp::Int, has_event::Bool, experienced_dhw::Float64, tolerance::Float64
)::Float64
    maximum_damage = 1.0 - m.floor_value
    recovery_rate = maximum_damage / (m.recovery_years - m.hold_years + 1)
    damage = m.damage[loc, grp]
    hold_left = m.hold_left[loc, grp]
    hold_left > 0 && (hold_left -= 1)
    hold_left == 0 && (damage = max(0.0, damage - recovery_rate))
    if has_event
        severity = tolerance > 0.0 ? min(1.0, experienced_dhw / tolerance) : (experienced_dhw > 0.0 ? 1.0 : 0.0)
        event_damage = maximum_damage * severity
        if event_damage > 0.0
            if event_damage > damage
                hold_event = max(1, round(Int, m.hold_years * severity^m.hold_exponent))
                hold_left = max(hold_left, hold_event)
            end
            damage = min(maximum_damage, damage + event_damage)
        end
    end
    m.damage[loc, grp] = damage
    m.hold_left[loc, grp] = hold_left
    return 1.0 - damage
end

# Optional larval-supply scaling for `run_model!`. Each helper is a separate method on a concrete argument type, so
# the call is resolved statically (juliac --trim=safe compatible: no abstract containers, no runtime type tests in the
# per-timestep loop). `nothing` scales by exactly 1f0, which leaves the original arithmetic bit-for-bit unchanged.
_check_recruit_multiplier(::Nothing, n_ts::Int, n_locs::Int, n_grps::Int) = nothing
function _check_recruit_multiplier(m::AbstractVector{<:Real}, n_ts::Int, n_locs::Int, n_grps::Int)
    length(m) == n_ts ||
        throw(DimensionMismatch("recruit_multiplier must have one entry per timestep"))
    return nothing
end
function _check_recruit_multiplier(m::AbstractMatrix{<:Real}, n_ts::Int, n_locs::Int, n_grps::Int)
    size(m) == (n_ts, n_grps) ||
        throw(DimensionMismatch("recruit_multiplier matrix must be (n_timesteps, n_groups)"))
    return nothing
end
function _check_recruit_multiplier(m::ToleranceDamageMultiplier, n_ts::Int, n_locs::Int, n_grps::Int)
    size(m.damage) == (n_locs, n_grps) ||
        throw(DimensionMismatch("ToleranceDamageMultiplier was built for a different (n_locs, n_groups)"))
    fill!(m.damage, 0.0)
    fill!(m.hold_left, 0)
    return nothing
end

@inline _recruit_scale(::Nothing, ts::Int, loc::Int, grp::Int, reef_state, dhw, depth_coeffs)::Float32 = 1.0f0
@inline _recruit_scale(m::AbstractVector{<:Real}, ts::Int, loc::Int, grp::Int, reef_state, dhw, depth_coeffs)::Float32 =
    Float32(m[ts])
@inline _recruit_scale(m::AbstractMatrix{<:Real}, ts::Int, loc::Int, grp::Int, reef_state, dhw, depth_coeffs)::Float32 =
    Float32(m[ts, grp])
function _recruit_scale(
    m::ToleranceDamageMultiplier, ts::Int, loc::Int, grp::Int, reef_state, dhw, depth_coeffs
)::Float32
    event = ts - m.lag_years
    if event >= 1
        experienced = Float64(dhw[event, loc]) * Float64(depth_coeffs[loc])
        tolerance = Float64(reef_state.wild_dhw_tolerances[max(event - 1, 1), loc, grp, 1])
        return Float32(_damage_step!(m, loc, grp, true, experienced, tolerance))
    end
    return Float32(_damage_step!(m, loc, grp, false, 0.0, 1.0))
end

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
  the reef each timestep (default: `0.06`). Either a scalar applied to every
  functional group or a vector with one value per group (length `n_groups`).
- `self_seed` : Fraction of recruitment attributed to self-seeding from the
  local population (default: `0.3`).
- `h²` : Narrow-sense heritability applied by the breeder's equation to each
  recruit cohort's tolerance (default: `0.3`).
- `recruit_multiplier` : Optional non-negative scaling of larval supply (default `nothing`: no
  scaling, original behaviour). Either a vector with one factor per timestep, applied to every
  functional group, or a matrix of size `(n_timesteps, n_groups)` with one factor per timestep and
  group (e.g. a regional disturbance whose effect differs by group thermal tolerance), or a
  [`ToleranceDamageMultiplier`](@ref), which judges each event against the group's current (evolving)
  thermal tolerance during the run.
- `forced_juveniles` : Optional `(n_timesteps, n_groups)` matrix of non-negative integer counts (single location
  only; default `nothing`: original behaviour). Natural recruitment is switched off. At the end of each timestep
  `ts >= 2` (after growth and the space cap) the number of wild colonies with diameter below
  `forced_juvenile_max_diameter` is set to `forced_juveniles[ts, grp]`: surplus colonies are removed at random and any
  shortfall is filled with new colonies drawn from the recruit size distribution. Row 1 is ignored (the initial
  population is the caller's). Tolerance statistics are carried forward, not updated, by added colonies.
- `forced_juvenile_max_diameter` : Juvenile diameter limit in cm (default `5.0`).
- `forced_juvenile_log` : Optional `(n_timesteps, n_groups, 2)` integer array, filled in place with the number of colonies
  the top-up added (`[ts, grp, 1]`) and removed (`[ts, grp, 2]`) at each timestep (rows without a top-up stay as passed).
  Requires `forced_juveniles`; default `nothing`.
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
    recruit_multiplier::Union{Nothing,AbstractVector{<:Real},AbstractMatrix{<:Real},ToleranceDamageMultiplier}=nothing,
    forced_juveniles::Union{Nothing,AbstractMatrix{<:Integer}}=nothing,
    forced_juvenile_max_diameter::Float32=5.0f0,
    forced_juvenile_log::Union{Nothing,AbstractArray{<:Integer,3}}=nothing,
    rng::AbstractRNG=Random.GLOBAL_RNG
)::Nothing
    dhw = Matrix{Float32}(env_conditions[:, :, At(:dhw)].data)
    return run_model!(
        reef_state, dhw;
        recruits=recruits, self_seed=self_seed, deploy_dhw_tol=deploy_dhw_tol,
        founder_dhw_tol_std=founder_dhw_tol_std, h²=h²,
        recruit_multiplier=recruit_multiplier, forced_juveniles=forced_juveniles,
        forced_juvenile_max_diameter=forced_juvenile_max_diameter,
        forced_juvenile_log=forced_juvenile_log, rng=rng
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
    recruit_multiplier::Union{Nothing,AbstractVector{<:Real},AbstractMatrix{<:Real},ToleranceDamageMultiplier}=nothing,
    forced_juveniles::Union{Nothing,AbstractMatrix{<:Integer}}=nothing,
    forced_juvenile_max_diameter::Float32=5.0f0,
    forced_juvenile_log::Union{Nothing,AbstractArray{<:Integer,3}}=nothing,
    rng::AbstractRNG=Random.GLOBAL_RNG
)::Nothing
    reset!(reef_state)

    timesteps::UnitRange{Int64} = 1:n_timesteps(reef_state)
    n_locs::Int64 = n_locations(reef_state)
    n_grps::Int64 = n_groups(reef_state)

    _check_recruit_multiplier(recruit_multiplier, n_timesteps(reef_state), n_locs, n_grps)
    _check_forced_juveniles(forced_juveniles, n_timesteps(reef_state), n_locs, n_grps)
    _check_forced_juvenile_log(forced_juvenile_log, forced_juveniles, n_timesteps(reef_state), n_grps)

    # Assumed proportion of larvae contributing to coral recruitment
    recruitment_proportion = recruits
    self_seeding_proportion = self_seed
    recruitment_proportion isa AbstractVector && length(recruitment_proportion) != n_grps &&
        throw(DimensionMismatch(
            "recruits has $(length(recruitment_proportion)) entries but the reef has $n_grps groups"
        ))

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
            prod = prod * self_seeding_proportion * _group_recruitment(recruitment_proportion, grp)
            # Optional per-timestep scaling of larval supply (e.g. regional disturbance years); `nothing` leaves the original path.
            prod = prod * _recruit_scale(recruit_multiplier, ts, loc, grp, reef_state, dhw, depth_coeffs)

            # Only allow recruitment if density threshold has not been reached
            # Note this is natural recruitment. Deployments are handled separately.
            all_pop = total_population(reef_state, prev_ts, loc)
            avail_d_for_recruitment = all_pop < total_possible_colonies[loc]
            # With forced juveniles, natural recruitment is switched off: the juvenile class is set from data below.
            if avail_d_for_recruitment && isnothing(forced_juveniles)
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

        # Forced juvenile state: after growth and the space cap, set the number of wild colonies below
        # `forced_juvenile_max_diameter` to the supplied count for this timestep (row 1 = initial population, not forced).
        if !isnothing(forced_juveniles)
            for loc in 1:n_locs, grp in 1:n_grps
                added, removed = _top_up_juveniles!(
                    reef_state, ts, loc, grp, Int(forced_juveniles[ts, grp]),
                    forced_juvenile_max_diameter, recruit_μ, recruit_σ, rng
                )
                if !isnothing(forced_juvenile_log)
                    forced_juvenile_log[ts, grp, 1] = added
                    forced_juvenile_log[ts, grp, 2] = removed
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
