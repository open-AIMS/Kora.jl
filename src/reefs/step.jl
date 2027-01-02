# step.jl -- resumable, stateful stepping API (`step!`), the game-facing
# counterpart to the whole-series `run_model!`.
#
# `run_model!` is whole-series-only: every call `reset!`s the reef and
# recomputes timesteps 1..n. Interactive consumers (e.g. the reef-manager
# game, one turn = one simulated year) need to advance a single timestep and
# keep the state. The per-timestep dynamics in `run_model!` are self-contained
# given the previous timestep's state, so stepping is a factorisation of the
# existing loop body, not new physics:
#
#   1. ts 1: deploy(ts=1) -> bleaching -> survival -> growth -> K-rescale
#   2. ts>1: larval production/settlement + tolerance update ->
#            deployment blending -> bleaching -> survival -> growth -> rescale
#
# Everything a resume needs lives in the `StepState` below. Population
# history stays in the ReefState arrays (indexed 1..next_ts); the two pieces
# of run-internal state that were previously loop-local (`has_deployments`,
# the per-step `recruits` cache) are carried here explicitly.

"""
    StepState

Resumable state for incremental stepping of a reef (see [`step!`](@ref)).

Construct with [`init_step_state!`](@ref) after `initialize_reef` +
`initialize_coral_population!` (and any deployment schedule), then advance one
timestep per call with `step!(state, dhw)`.

# Fields
- `reef` : the `ReefState` being advanced. Its timestep arrays are indexed
  1..`next_ts`; slot `next_ts` always holds the current (fully processed)
  state.
- `recruits` : per-(location, group) cached recruit diameters for the most
  recent timestep (consumed by the next step's mortality pass), mirroring
  `run_model!`'s loop-local cache.
- `has_deployments` : whether any deployed corals exist yet (equivalent to
  the previous full-array scan, without the O(N) cost).
- `next_ts` : the timestep the NEXT `step!` call will write into.
- `recruits_rate`, `self_seed_rate`, `deploy_dhw_tol`, `h_sq`, `tol_std` :
  per-step parameters, stored so repeated `step!` calls need only `(state, dhw)`.
"""
mutable struct StepState
    reef::ReefState
    recruits::Matrix{Vector{Float32}}
    has_deployments::Bool
    next_ts::Int
    recruits_rate::Float32
    self_seed_rate::Float32
    deploy_dhw_tol::Float32
    h_sq::Float32
    tol_std::Vector{Float32}
end

function _empty_recruit_cache(n_locs::Int, n_grps::Int)::Matrix{Vector{Float32}}
    r = Matrix{Vector{Float32}}(undef, n_locs, n_grps)
    for i in eachindex(r)
        r[i] = Float32[]
    end
    return r
end

"""
    init_step_state!(reef; recruits=0.06f0, self_seed=0.3f0, deploy_dhw_tol=0.0f0, h²=0.3f0, tol_std=founder_dhw_tolerance_std(n_groups(reef)), rng=nothing)

Prepare a `ReefState` (already population-initialised; deployment schedule
optional) for incremental stepping. The first `step!` call performs the
timestep-1 processing pass.

`rng`, when given, is stored for convenience; every `step!` call must pass the
same (continuing) RNG to stay reproducible.
"""
function init_step_state!(
    reef::ReefState;
    recruits::Float32=0.06f0,
    self_seed::Float32=0.3f0,
    deploy_dhw_tol::Float32=0.0f0,
    h²::Float32=0.3f0,
    tol_std::AbstractVector=founder_dhw_tolerance_std(n_groups(reef)),
    rng::Union{Nothing,AbstractRNG}=nothing
)::StepState
    # Resolve to concrete Int before reset!: its @simd loops carry their
    # bounds as type parameters, and calling it from a wrapper whose
    # n_locations/n_groups results are not statically Int (e.g. the
    # untyped convenience step!(reef, dhw, rng)) miscompiles.
    n_locs::Int = n_locations(reef)
    n_grps::Int = n_groups(reef)
    reset!(reef)
    # Seed the deployed-tolerance slot at ts=1 so a step into ts=2 that lands
    # a deployment can blend against a defined previous value (run_model!
    # writes deployed_dhw_tolerances[1] only when ts=1 has deployments; a
    # zero carries the same "no deployed cohort" semantics).
    _ts = Vector{Float32}(tol_std)
    return StepState(
        reef, _empty_recruit_cache(n_locs, n_grps), false, 1,
        recruits, self_seed, deploy_dhw_tol, h², _ts
    )
end

# Internal: carry-forward / deployment-blend of the deployed cohort's mean
# tolerance from prev_ts to ts (run_model!'s ts-loop body, extracted).
function _carry_deployed_mean!(
    reef::ReefState, ts::Int, loc::Int, grp::Int,
    n_deploy::Int, n_existing::Int, deploy_dhw_tol::Float32
)::Nothing
    reef.deployed_dhw_tolerances[ts, loc, grp, 1] =
        reef.deployed_dhw_tolerances[ts - 1, loc, grp, 1]
    if n_deploy > 0
        new_deploy_mean = reef.wild_dhw_tolerances[ts, loc, grp, 1] + deploy_dhw_tol
        total_n = n_deploy + n_existing
        if total_n > 0
            reef.deployed_dhw_tolerances[ts, loc, grp, 1] = Float32(
                (new_deploy_mean * n_deploy +
                 reef.deployed_dhw_tolerances[ts - 1, loc, grp, 1] * n_existing) / total_n
            )
        else
            reef.deployed_dhw_tolerances[ts, loc, grp, 1] = new_deploy_mean
        end
    end
    return nothing
end

# Internal: growth + carrying-capacity rescale for one timestep (both
# run_model! variants share this; the 0.85-proportion reorder and the
# sqrt(K/C) overshoot rescale, including the 8-ulp conservative margin).
function _step_growth!(
    reef::ReefState, ts::Int, n_locs::Int, n_grps::Int,
    inflection_points::Vector{Float32}
)::Nothing
    total_covers = coral_cover(reef, ts - 1)
    cover_proportions = total_covers ./ reef.carrying_capacity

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
                reef, grp, inflection_points[grp],
                reef.wild_population[ts, :, grp], cover_proportions
            )
            total_covers = coral_cover(reef, ts)
            cover_proportions = total_covers ./ reef.carrying_capacity

            apply_growth!(
                reef, grp, inflection_points[grp],
                reef.deployed_population[ts, :, grp], cover_proportions
            )
            total_covers = coral_cover(reef, ts)
            cover_proportions = total_covers ./ reef.carrying_capacity
        end
    else
        @inbounds for grp in 1:n_grps
            apply_growth!(
                reef, grp, inflection_points[grp],
                reef.wild_population[ts, :, grp], cover_proportions
            )
            apply_growth!(
                reef, grp, inflection_points[grp],
                reef.deployed_population[ts, :, grp], cover_proportions
            )
        end
    end

    # Sigmoid space_constraint can still allow small within-step overshoot:
    # scale diameters at any location that exceeded K (cover ∝ d², so scale
    # d by sqrt(K/C)); the margin absorbs Float32 summation rounding.
    total_covers = coral_cover(reef, ts)
    @inbounds for loc in 1:n_locs
        if total_covers[loc] > reef.carrying_capacity[loc]
            scale = sqrt(reef.carrying_capacity[loc] / total_covers[loc])
            scale *= 1.0f0 - 8.0f0 * eps(Float32)
            @inbounds for grp in 1:n_grps
                reef.wild_population[ts, loc, grp] .*= scale
                reef.deployed_population[ts, loc, grp] .*= scale
            end
        end
    end
    return nothing
end

"""
    step!(state::StepState, dhw::Matrix{Float32}; rng)

Advance the reef simulation by exactly one timestep (from `state.next_ts - 1`
to `state.next_ts`), writing into the reef's timestep arrays and returning the
timestep just written.

The first call processes timestep 1 (deployment at ts=1, initial bleaching
and background mortality); subsequent calls process timesteps 2, 3, ... with
the full dynamics: larval production and settlement, tolerance update
(breeder's equation), deployment blending, bleaching mortality, background
survival, growth and carrying-capacity rescale.

`dhw` must have at least `state.next_ts` rows (one per simulated year; extra
rows are ignored). `rng` drives recruitment sampling, deployment size draws
and background survival — pass a continuing generator for reproducibility.

# Example
```julia
reef = initialize_reef(; n_timesteps=50, ...)
initialize_coral_population!(reef; rng)
state = init_step_state!(reef; rng)
for year in 1:50
    step!(state, dhw; rng)   # one turn == one year
end
```

# See Also
[`init_step_state!`](@ref), [`run_model!`](@ref)
"""
function step!(state::StepState, dhw::Matrix{Float32}; rng::AbstractRNG)::Int
    reef = state.reef
    ts = state.next_ts
    n_locs = n_locations(reef)
    n_grps = n_groups(reef)
    prev_ts = ts - 1

    carrying_cap = reef.carrying_capacity
    total_possible_colonies = carrying_cap .* reef.density
    depth_coeffs = depth_coefficient.(reef.depths)
    inflection_points = growth_inflection_point(n_grps)
    maturity_thresholds = mature_size_thresholds(n_grps)
    pop_capacity = length(reef._pop_buffer)

    # Clear the recruit cache for this step (mirrors run_model!'s per-ts reset)
    @inbounds for i in eachindex(state.recruits)
        empty!(state.recruits[i])
    end

    if ts == 1
        # ── Deployment at ts=1 (outplanted corals are mature and can reproduce
        # immediately) ─────────────────────────────────────────────────────────
        @inbounds for loc in 1:n_locs, grp in 1:n_grps
            if reef.deployment_times[1, loc, grp] > 0
                n_deploy_1 = Int64(reef.deployment_times[1, loc, grp])
                deploy_corals!(reef, 1, loc, n_deploy_1, grp, rng)
                state.has_deployments = true
                reef.deployed_dhw_tolerances[1, loc, grp, 1] =
                    reef.wild_dhw_tolerances[1, loc, grp, 1] + state.deploy_dhw_tol
            end
        end

        # ── Initial bleaching + background mortality (ts=1) ──────────────────
        @inbounds for loc in 1:n_locs, grp in 1:n_grps
            with_recruits = wild_with_recruits(
                reef, 1, loc, grp, state.recruits[loc, grp], pop_capacity
            )

            tols = @inbounds Vector{Float32}([
                reef.wild_dhw_tolerances[1, loc, grp, 1],
                reef.wild_dhw_tolerances[1, loc, grp, 2]
            ])
            new_mean, new_std, area_lost = bleaching_mortality!(
                with_recruits, dhw[1, loc], depth_coeffs[loc], tols, grp
            )
            reef.wild_dhw_tolerances[1, loc, grp, 1] = new_mean
            reef.wild_dhw_tolerances[1, loc, grp, 2] = new_std

            apply_survival!(reef, grp, with_recruits, rng)

            deployed_diams = deployed_population(reef, 1, loc, grp)
            if !isempty(deployed_diams)
                deployed_diams_copy = copy(deployed_diams)
                deployed_tols = Vector{Float32}([
                    reef.deployed_dhw_tolerances[1, loc, grp, 1],
                    reef.wild_dhw_tolerances[1, loc, grp, 2]
                ])
                deployed_new_mean, _, _ = bleaching_mortality!(
                    deployed_diams_copy, dhw[1, loc], depth_coeffs[loc], deployed_tols, grp
                )
                reef.deployed_dhw_tolerances[1, loc, grp, 1] = deployed_new_mean
                apply_survival!(reef, grp, deployed_diams_copy, rng)
                update_deployed_sample!(
                    reef, 1, loc, grp, compact_positive!(deployed_diams_copy)
                )
            end

            update_wild_sample!(reef, 1, loc, grp, compact_positive!(with_recruits))
        end

        # No growth at ts=1: mirroring run_model!, growth + carrying-capacity
        # rescale only apply from ts=2 onwards (growth reads the prior year's
        # cover, and there is no ts=0).
    else
        # ── ts > 1: settlement + tolerance update, then deployment blending ──
        total_covers = coral_cover(reef, prev_ts)
        @inbounds for loc in 1:n_locs, grp in 1:n_grps
            prod = larval_production(reef, maturity_thresholds, prev_ts, loc, grp)
            prod = prod * state.self_seed_rate * state.recruits_rate

            all_pop = total_population(reef, prev_ts, loc)
            if all_pop < total_possible_colonies[loc]
                available_space = max(carrying_cap[loc] - total_covers[loc], 0.0)
                prod = (prod / carrying_cap[loc]) * available_space
                settlement_prop = min.((available_space * 50), prod)
                n_loc_recruits = floor(Int64, settlement_prop)
            else
                n_loc_recruits = 0
            end

            if n_loc_recruits > 0
                state.recruits[loc, grp] = rand_truncated_normal(
                    rng, 1.5f0, 0.2f0, 0.5f0, 2.5f0, n_loc_recruits
                )
                if state.has_deployments
                    update_coral_tolerances!(
                        reef, ts, loc, grp, n_loc_recruits;
                        h²=state.h_sq,
                        founder_dhw_tol_std=state.tol_std,
                        has_deployments=true
                    )
                else
                    _update_coral_tolerances_wild_only!(
                        reef, ts, loc, grp, n_loc_recruits, state.h_sq;
                        founder_dhw_tol_std=state.tol_std
                    )
                end
            else
                # No recruits: carry the previous tolerance forward unchanged
                reef.wild_dhw_tolerances[ts, loc, grp, 1] =
                    reef.wild_dhw_tolerances[prev_ts, loc, grp, 1]
                reef.wild_dhw_tolerances[ts, loc, grp, 2] =
                    reef.wild_dhw_tolerances[prev_ts, loc, grp, 2]
            end

            # Deployment blending (mean carries forward; new deployments mix in)
            if reef.deployment_times[ts, loc, grp] > 0
                n_deploy = Int64(reef.deployment_times[ts, loc, grp])
                n_existing = length(deployed_population(reef, prev_ts, loc, grp))
                _carry_deployed_mean!(
                    reef, ts, loc, grp, n_deploy, n_existing, state.deploy_dhw_tol
                )
                deploy_corals!(reef, ts, loc, n_deploy, grp, rng)
                state.has_deployments = true
            else
                reef.deployed_dhw_tolerances[ts, loc, grp, 1] =
                    reef.deployed_dhw_tolerances[prev_ts, loc, grp, 1]
            end
        end

        # ── Mortality: bleaching then background, wild and deployed pools ────
        @inbounds for loc in 1:n_locs, grp in 1:n_grps
            with_recruits = wild_with_recruits(
                reef, prev_ts, loc, grp, state.recruits[loc, grp], pop_capacity
            )

            tols = @inbounds Vector{Float32}([
                reef.wild_dhw_tolerances[ts, loc, grp, 1],
                reef.wild_dhw_tolerances[ts, loc, grp, 2]
            ])
            new_mean, new_std, area_lost = bleaching_mortality!(
                with_recruits, dhw[ts, loc], depth_coeffs[loc], tols, grp
            )
            reef.wild_dhw_tolerances[ts, loc, grp, 1] = new_mean
            reef.wild_dhw_tolerances[ts, loc, grp, 2] = new_std

            apply_survival!(reef, grp, with_recruits, rng)

            prev_deployed_diams = deployed_population(reef, prev_ts, loc, grp)
            fresh_deployed_diams = deployed_population(reef, ts, loc, grp)
            if !isempty(prev_deployed_diams) || !isempty(fresh_deployed_diams)
                deployed_diams_copy = vcat(prev_deployed_diams, fresh_deployed_diams)
                deployed_tols = Vector{Float32}([
                    reef.deployed_dhw_tolerances[ts, loc, grp, 1],
                    reef.wild_dhw_tolerances[ts, loc, grp, 2]
                ])
                deployed_new_mean, _, _ = bleaching_mortality!(
                    deployed_diams_copy, dhw[ts, loc], depth_coeffs[loc], deployed_tols, grp
                )
                reef.deployed_dhw_tolerances[ts, loc, grp, 1] = deployed_new_mean
                apply_survival!(reef, grp, deployed_diams_copy, rng)
                update_deployed_sample!(
                    reef, ts, loc, grp, compact_positive!(deployed_diams_copy)
                )
            end

            update_wild_sample!(reef, ts, loc, grp, compact_positive!(with_recruits))
        end

        _step_growth!(reef, ts, n_locs, n_grps, inflection_points)
    end

    state.next_ts += 1
    return ts
end

# WasmTarget-compatible positional form (no kwarg dispatch in the compiled
# module): step!(reef, dhw, rng).
function step!(reef::ReefState, dhw::Matrix{Float32}, rng::AbstractRNG)::Int
    state = init_step_state!(reef)
    return step!(state, dhw; rng)
end
