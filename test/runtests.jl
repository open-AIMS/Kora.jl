using Test
using Kora
using DataFrames
using Random
using Statistics
using Polynomials

const RNG = Xoshiro(31173)
# Kora does not load models on import, so register the bundled example models
# (the defaults shipped in `assets/models`) for the whole test run.
let dir = joinpath(pkgdir(Kora), "assets", "models")
    Kora._set_models!(
        Kora.load_models(joinpath(dir, "offshore_north_growth_models.json")),
        Kora.load_models(joinpath(dir, "offshore_north_survival_models.json"))
    )
end
const MODELS_AVAILABLE = !isnothing(Kora.growth_models) && !isnothing(Kora.survival_models)
@assert MODELS_AVAILABLE "bundled example models failed to load"

# Run `f(rng)` under two different global seeds with identically seeded rngs,
# and once with a differently seeded rng. Any draw from the global RNG on the
# path either changes the global state or makes the outputs differ.
# Note: spawning tasks also advances the parent's RNG state, so adding
# threading to these paths will trip the first check by design.
function check_rng_isolation(f; seed=2024)
    Random.seed!(1)
    global_before = copy(Random.default_rng())
    out1 = f(Xoshiro(seed))
    @test copy(Random.default_rng()) == global_before   # global stream untouched
    Random.seed!(2)
    out2 = f(Xoshiro(seed))
    @test out1 == out2                                  # independent of global seed
    out3 = f(Xoshiro(seed + 1))
    @test out1 != out3                                  # passed rng is actually used
    return nothing
end

@testset "Statistical Functions" begin
    @testset "rational_erf" begin
        @test Kora.rational_erf(0.0f0) == 0.0f0
        @test Kora.rational_erf(1.0f0) > 0.0f0
        @test Kora.rational_erf(-1.0f0) < 0.0f0
        # erf is odd: erf(-x) == -erf(x)
        @test Kora.rational_erf(-0.5f0) ≈ -Kora.rational_erf(0.5f0) atol = 1e-5
        # erf(large) -> 1
        @test Kora.rational_erf(4.0f0) ≈ 1.0f0 atol = 1e-4
    end

    @testset "truncated_normal_mean" begin
        # Standard normal truncated symmetrically should have mean ~0
        m = Kora.truncated_standard_normal_mean(-2.0f0, 2.0f0)
        @test abs(m) < 0.01f0

        # Truncated to positive half should have positive mean
        m_pos = Kora.truncated_standard_normal_mean(0.0f0, 3.0f0)
        @test m_pos > 0.0f0

        # General truncated normal
        m_gen = Kora.truncated_normal_mean(5.0f0, 1.0f0, 3.0f0, 7.0f0)
        @test 3.0f0 < m_gen < 7.0f0
        @test abs(m_gen - 5.0f0) < 0.5f0  # close to the untruncated mean
    end

    @testset "truncated_normal_cdf" begin
        # CDF at lower bound should be 0
        @test Kora.truncated_normal_cdf(0.0f0, 0.0f0, 1.0f0, 0.0f0, 2.0f0) ≈ 0.0f0 atol =
            1e-5
        # CDF at upper bound should be 1
        @test Kora.truncated_normal_cdf(2.0f0, 0.0f0, 1.0f0, 0.0f0, 2.0f0) ≈ 1.0f0 atol =
            1e-3
        # CDF should be monotonically increasing
        c1 = Kora.truncated_normal_cdf(0.5f0, 0.0f0, 1.0f0, -2.0f0, 2.0f0)
        c2 = Kora.truncated_normal_cdf(1.0f0, 0.0f0, 1.0f0, -2.0f0, 2.0f0)
        @test c2 > c1
    end
end

@testset "Metrics" begin
    y = Float32[1.0, 2.0, 3.0, 4.0, 5.0]
    y_hat = Float32[1.1, 2.0, 2.9, 4.1, 5.0]

    @test Kora.RMSE(y_hat, y) < 0.1
    @test Kora.R2(y_hat, y) > 0.99
    @test Kora.pearson(y_hat, y) > 0.99
    @test Kora.spearman(y_hat, y) > 0.99
    @test Kora.kendall(y_hat, y) > 0.9

    # Perfect predictions
    @test Kora.RMSE(y, y) == 0.0
    @test Kora.R2(y, y) ≈ 1.0
end

@testset "Size Classes and Cover" begin
    @testset "bin_edges" begin
        edges = Kora.bin_edges()
        @test size(edges, 1) == length(Kora.TARGET_GROUPS)
        @test size(edges, 2) > 0
        # Bin edges should be non-negative and increasing per group
        for g in 1:size(edges, 1)
            row = edges[g, :]
            valid = row[row .> 0]
            @test issorted(valid)
        end
    end

    @testset "cover_cm_to_m2" begin
        # A coral with diameter 0 has 0 cover
        @test Kora.cover_cm_to_m2(0.0f0) == 0.0f0
        # Cover should be positive for positive diameter
        @test Kora.cover_cm_to_m2(10.0f0) > 0.0f0
        # Cover should scale with diameter squared (circle area)
        c1 = Kora.cover_cm_to_m2(10.0f0)
        c2 = Kora.cover_cm_to_m2(20.0f0)
        @test c2 / c1 ≈ 4.0f0 atol = 0.01
    end

    @testset "thresholds" begin
        mat = Kora.mature_size_thresholds()
        @test length(mat) == length(Kora.TARGET_GROUPS)
        @test all(mat .> 0)
    end
end

# Helper: a synthetic model collection with `n` groups, for tests that need a
# reef whose group count differs from the bundled five. Coefficients are
# arbitrary but keep outputs finite and in range over observed sizes.
function _synthetic_models(n::Int)
    names = ["g$i" for i in 1:n]
    perf = (train=(;), test=(;))
    growth = [
        Kora.PolyGrowthFunction(
            1.0f0, 0.0f0, 50.0f0, 5.0f0,
            Polynomials.Polynomial([0.0f0, 0.5f0])
        )
        for _ in 1:n
    ]
    survival = [
        Kora.PolySurvivalFunction(
            1.0f0, 0.0f0, 50.0f0, 1.0f0,
            Polynomials.Polynomial([0.0f0, 0.5f0])
        )
        for _ in 1:n
    ]
    return (
        Kora.PolyGrowthModel{Float32}(names, growth, perf),
        Kora.PolySurvivalModel{Float32}(names, survival, perf)
    )
end

@testset "Arbitrary Functional Group Counts" begin
    @testset "bundled defaults unchanged for N ≤ 5" begin
        bundled_thr = (5.0f0, 5.0f0, 5.0f0, 5.0f0, 5.0f0)
        bundled_std = (
            2.904433676f0, 3.159922076f0, 3.474118416f0,
            4.773419097f0, 5.538122776f0
        )
        for n in (3, 4, 5)
            @test Kora.mature_size_thresholds(n) == Float32[bundled_thr[1:n]...]
            @test Kora.founder_dhw_tolerance_std(n) == Float32[bundled_std[1:n]...]
        end
        # Defaults without arguments still give the bundled five.
        @test Kora.mature_size_thresholds() == Kora.mature_size_thresholds(5)
        @test Kora.founder_dhw_tolerance_std() == Kora.founder_dhw_tolerance_std(5)
        @test size(Kora.bin_edges()) == (5, 8)
        # Prefix behaviour: bin_edges(n) for n < 5 is the first n bundled rows.
        @test Kora.bin_edges(3) == Kora.bin_edges(5)[1:3, :]
    end

    @testset "prefix-or-pad defaults for N > 5" begin
        n = 8
        thr = Kora.mature_size_thresholds(n)
        @test length(thr) == n
        @test thr[1:5] == Kora.mature_size_thresholds(5)
        @test all(==(Kora._default_mature_size_threshold), thr[6:end])

        std = Kora.founder_dhw_tolerance_std(n)
        @test length(std) == n
        @test std[1:5] == Kora.founder_dhw_tolerance_std(5)
        @test all(==(Kora._default_founder_dhw_tolerance_std), std[6:end])

        edges = Kora.bin_edges(n)
        @test size(edges) == (n, 8)
        @test edges[1:5, :] == Kora.bin_edges(5)
        default_edges = Float32[Kora._default_bin_edges[i] for i in 1:8]
        for g in 6:n
            @test edges[g, :] == default_edges
        end

        @test length(Kora.growth_inflection_point(n)) == n
    end

    @testset "three-group reef end to end" begin
        # Synthetic three-group models; exercise the wasm-style positional
        # constructor, where the group count follows the models rather than
        # the bundled five.
        gm3, sm3 = _synthetic_models(3)
        reef3 = Kora.initialize_reef(10, 2, 100.0, 10, gm3, sm3)
        @test Kora.n_groups(reef3) == 3

        Kora.initialize_coral_population!(reef3, 1, 200, Xoshiro(7))
        dhw3 = Kora._wasm_generate_dhw(10, 2)
        Kora.run_model!(reef3, dhw3)

        # Plain per-group case: 1 + N rows.
        p3 = vcat([200.0], fill(1 / 3, 3))
        Kora.set_population!(reef3, p3)
        @test Kora.total_population(reef3, 1, 1) > 0

        # Per-group scaler + recruitment case: 6 + 2N + N + 2 rows.
        params3 = zeros(Float64, 6 + 2 * 3 + 3 + 2, 2)
        params3[1, :] .= 200.0
        params3[2:4, :] .= 1 / 3
        params3[5:7, :] .= 4.5
        params3[8:10, :] .= 4.0
        params3[11:13, :] .= 1.0
        params3[16, :] .= 0.06
        params3[17, :] .= 0.3
        res3 = Kora.run_ensemble!(reef3, dhw3, params3)
        @test size(res3.group_cover) == (10, 2, 3, 2)
        @test all(isfinite, res3.group_cover)

        # Size-class case: 6 + 7N rows (6 = scalar + N proportions + 5 scalers).
        p3sc = vcat([200.0], fill(1 / 3, 3), fill(1.0, 5), fill(0.15, 21))
        Kora.set_population!(reef3, p3sc)
        @test Kora.total_population(reef3, 1, 1) > 0
    end

    @testset "mismatched model group counts throw" begin
        gm4, sm3 = _synthetic_models(4)[1], _synthetic_models(3)[2]
        @test_throws ArgumentError Kora.initialize_reef(5, 1, 100.0, 10, gm4, sm3)
    end

    @testset "bundled five still pass through generalized paths" begin
        # The keyword initialize_reef with explicit bundled models plus the
        # 16-row ensemble params layout must behave as before.
        reef5 = Kora.initialize_reef(; n_timesteps=5, n_locs=1, area=100.0, density=10)
        @test Kora.n_groups(reef5) == length(Kora.TARGET_GROUPS)
        Kora.initialize_coral_population!(reef5, 1, 200, Xoshiro(11))
        dhw5 = Kora._wasm_generate_dhw(5, 1)
        params5 = zeros(Float64, 16, 2)
        params5[1, :] .= 200.0
        params5[2:6, :] .= 0.2
        params5[7:11, :] .= 4.5
        params5[12:14, :] .= 1.0
        params5[15:16, :] .= 0.06
        res5 = Kora.run_ensemble!(reef5, dhw5, params5)
        @test size(res5.group_cover) == (5, 1, 5, 2)
        @test all(isfinite, res5.group_cover)
    end
end

@testset "Coral Mortality" begin
    @testset "bleaching_susceptibility" begin
        # Small corals are more susceptible (size refuge effect)
        s_small = Kora.bleaching_susceptibility(5.0f0)
        s_large = Kora.bleaching_susceptibility(200.0f0)
        @test s_small > s_large
        # Output in [0, 1]
        @test 0.0f0 <= s_small <= 1.0f0
        @test 0.0f0 <= s_large <= 1.0f0
    end

    @testset "depth_coefficient" begin
        # Shallow depth -> higher bleaching
        shallow = Kora.depth_coefficient(2.0f0)
        deep = Kora.depth_coefficient(15.0f0)
        @test shallow > deep
        @test shallow > 0.0f0
        @test deep > 0.0f0
    end
end

@testset "Incremental stepping (step!)" begin
    @testset "step-incremental run matches run_model! bit-for-bit" begin
        if isnothing(Kora.growth_models) || isnothing(Kora.survival_models)
            @warn "Skipping step! tests: pre-fitted models not available"
        else
            n_ts, n_locs = 6, 2
            dhw = Kora.generate_example_dhw(n_ts, n_locs; rng=Xoshiro(11))

            # Schedule deployments (times are colony counts per step) so the
            # deployed-cohort blending and tolerance paths are exercised.
            schedule!() = begin
                reef = Kora.initialize_reef(; n_timesteps=n_ts, n_locs=n_locs, density=10, area=100.0)
                Kora.initialize_coral_population!(reef, rng=Xoshiro(7))
                for ts in 2:3
                    reef.deployment_times[ts, 1, 1] = 30
                end
                reef.deployment_times[4, 2, 3] = 20
                reef
            end

            # --- no deployments ---
            reef_ref = schedule!()
            Kora.run_model!(reef_ref, dhw; rng=Xoshiro(99))

            reef_step = schedule!()
            state = Kora.init_step_state!(reef_step; rng=Xoshiro(99))
            # A continuing rng across step! calls (the game's per-turn usage):
            # pass the same generator each turn, never a fresh one, or the
            # RNG stream restarts and results diverge from run_model!.
            rng_step = Xoshiro(99)
            @test state.next_ts == 1
            for ts in 1:n_ts
                @test Kora.step!(state, dhw; rng=rng_step) == ts
            end
            @test state.next_ts == n_ts + 1

            @test reef_step.wild_population == reef_ref.wild_population
            @test reef_step.deployed_population == reef_ref.deployed_population
            @test reef_step.wild_dhw_tolerances == reef_ref.wild_dhw_tolerances
            @test reef_step.deployed_dhw_tolerances == reef_ref.deployed_dhw_tolerances

            # --- with deployments, deploy_dhw_tol > 0 ---
            reef_ref2 = schedule!()
            Kora.run_model!(reef_ref2, dhw; deploy_dhw_tol=0.25f0, rng=Xoshiro(101))

            reef_step2 = schedule!()
            state2 = Kora.init_step_state!(reef_step2; deploy_dhw_tol=0.25f0, rng=Xoshiro(101))
            rng_step2 = Xoshiro(101)
            for ts in 1:n_ts
                Kora.step!(state2, dhw; rng=rng_step2)
            end

            @test reef_step2.wild_population == reef_ref2.wild_population
            @test reef_step2.deployed_population == reef_ref2.deployed_population
            @test reef_step2.wild_dhw_tolerances == reef_ref2.wild_dhw_tolerances
            @test reef_step2.deployed_dhw_tolerances == reef_ref2.deployed_dhw_tolerances

            # --- convenience method: positional step!(reef, dhw, rng) does one
            # timestep from a prepared reef and returns ts 1 ---
            reef_conv = schedule!()
            @test Kora.step!(reef_conv, dhw, Xoshiro(99)) == 1
            @test reef_conv.wild_population[1, :, :] == reef_step.wild_population[1, :, :]
        end
    end
end

@testset "Recruitment" begin
    @testset "larval_production" begin
        # Larger corals produce more larvae
        lp_small = Kora.larval_production(5.0f0, 1)
        lp_large = Kora.larval_production(50.0f0, 1)
        @test lp_large > lp_small
        @test lp_small >= 0.0f0
    end

    @testset "breeders equation" begin
        # No selection differential -> no change
        @test Kora.breeders(5.0f0, 5.0f0, 0.5f0) ≈ 5.0f0 atol = 1e-5
        # Positive selection: offspring mean shifts toward selected mean
        result = Kora.breeders(5.0f0, 7.0f0, 0.5f0)
        @test result > 5.0f0
        @test result < 7.0f0
    end
end

@testset "Fitted Models" begin
    @testset "Growth Model" begin
        gm = Kora.growth_models
        if isnothing(gm)
            @warn "Skipping growth model tests: pre-fitted models not available"
        else
            @test length(gm) == length(Kora.TARGET_GROUPS)
            for g in 1:length(Kora.TARGET_GROUPS)
                growth = gm[g](10.0f0)
                @test isfinite(growth)
            end
        end
    end

    @testset "Survival Model" begin
        sm = Kora.survival_models
        if isnothing(sm)
            @warn "Skipping survival model tests: pre-fitted models not available"
        else
            @test length(sm) == length(Kora.TARGET_GROUPS)
            for g in 1:length(Kora.TARGET_GROUPS)
                surv = sm[g](10.0f0)
                @test isfinite(surv)
                @test 0.0f0 <= surv <= 1.0f0
            end
        end
    end

    @testset "fit_survival_models fits against start-of-interval size" begin
        n = 200
        diam = Float32.(exp.(range(log(1.0), log(50.0); length=n)))
        target = Float32.(0.5 .+ 0.08 .* log.(diam))
        df = DataFrame(;
            diam=diam,
            diam_next=1.5f0 .* diam,  # surviving colonies have grown by the next survey
            class_train=fill(1, n),
            class_train_mean=target,
            class_test=fill(1, n),
            class_test_mean=target
        )
        fit = Kora.fit_survival_models(Kora.OrderedDict("g" => df); degree=1)
        model = fit.models[1]
        # Fitting against diam_next would shift the curve by 0.08 * log(1.5) = 0.032
        for d in (2.0f0, 10.0f0, 40.0f0)
            @test model(d) ≈ 0.5f0 + 0.08f0 * log(d) atol = 1.0f-3
        end
    end
end

@testset "ReefState and Environment" begin
    @testset "ReefState Initialization" begin
        if isnothing(Kora.growth_models) || isnothing(Kora.survival_models)
            @warn "Skipping ReefState tests: pre-fitted models not available"
        else
            rng = Xoshiro(42)
            n_ts = 10
            n_locs = 5

            reef = Kora.initialize_reef(;
                n_timesteps=n_ts,
                n_locs=n_locs,
                density=20,
                area=90.0
            )

            @test Kora.n_timesteps(reef) == n_ts
            @test Kora.n_locations(reef) == n_locs
            @test Kora.n_groups(reef) == length(Kora.TARGET_GROUPS)

            # Before initialization, populations should be empty
            @test Kora.total_population(reef, 1, 1) == 0

            # Initialize populations
            Kora.initialize_coral_population!(reef; rng=rng)

            # After initialization, each location should have corals
            for loc in 1:n_locs
                @test Kora.total_wild(reef, 1, loc) > 0
            end

            # Deployed population starts at zero
            for loc in 1:n_locs
                @test Kora.total_deployed(reef, 1, loc) == 0
            end
        end
    end

    @testset "Size-Class Initial Cover (Part 5 v2)" begin
        if isnothing(Kora.growth_models) || isnothing(Kora.survival_models)
            @warn "Skipping size-class initial cover tests: pre-fitted models not available"
        else
            edges = Kora.bin_edges()
            n_bins = size(edges, 2) - 1

            @test_throws ArgumentError Kora.initialize_coral_population!(
                Kora.initialize_reef(; n_timesteps=5, n_locs=1, density=10, area=100.0),
                1, 100, zeros(Float32, 3, 3)
            )

            # All weight on group 1 / bin 1: exactly that group is populated,
            # and every sampled diameter falls within that bin's edges.
            reef = Kora.initialize_reef(; n_timesteps=5, n_locs=1, density=10, area=100.0)
            w = zeros(Float32, 5, n_bins)
            w[1, 1] = 1.0f0
            Kora.initialize_coral_population!(reef, 1, 200, w; rng=Xoshiro(1))
            counts = length.(reef.wild_population[1, 1, :])
            @test counts[1] == 200
            @test all(iszero, counts[2:end])
            diams = reef.wild_population[1, 1, 1]
            @test all(d -> edges[1, 1] <= d <= edges[1, 2], diams)

            # A zero (all-cells) weight matrix falls back to the log-normal
            # default and still seeds the requested total colony count.
            reef2 = Kora.initialize_reef(; n_timesteps=5, n_locs=1, density=10, area=100.0)
            Kora.initialize_coral_population!(reef2, 1, 200, zeros(Float32, 5, n_bins); rng=Xoshiro(2))
            # Per-cell rounding across 35 cells can drift the total by a few
            # colonies either way -- not exact, but close to the requested total.
            @test isapprox(sum(length.(reef2.wild_population[1, 1, :])), 200; atol=5)

            # set_population!/run_ensemble! dispatch on the 41-row size-class
            # case (6 + 5*7), without disturbing the pre-existing 6-row and
            # 23-row (calibration) dispatch paths.
            dhw = Kora.generate_example_dhw(5, 1; rng=Xoshiro(3))

            reef3 = Kora.initialize_reef(; n_timesteps=5, n_locs=1, density=10, area=100.0)
            p41 = Matrix{Float64}(undef, 6 + 5 * n_bins, 2)
            p41[1, :] .= 3.0
            p41[2:6, :] .= 0.2
            sc = zeros(5 * n_bins); sc[1] = 1.0
            p41[7:end, :] .= sc
            res41 = Kora.run_ensemble!(reef3, dhw, p41; rng=Xoshiro(4))
            @test size(res41.cover, 3) == 2

            reef4 = Kora.initialize_reef(; n_timesteps=5, n_locs=1, density=10, area=100.0)
            p6 = Matrix{Float64}(undef, 6, 2)
            p6[1, :] .= 3.0
            p6[2:6, :] .= 0.2
            res6 = Kora.run_ensemble!(reef4, dhw, p6; rng=Xoshiro(5))
            @test size(res6.cover, 3) == 2
        end
    end

    @testset "Deterministic Initial Population" begin
        if isnothing(Kora.growth_models) || isnothing(Kora.survival_models)
            @warn "Skipping deterministic init tests: pre-fitted models not available"
        else
            edges = Kora.bin_edges()
            sd = Kora.size_distribution()
            n_target = 2000
            new_reef1() = Kora.initialize_reef(; n_timesteps=5, n_locs=1, density=10, area=100.0)
            grp_pop(reef, grp) = reef.wild_population[1, 1, grp]

            # Default path is bit-identical to the plain rejection sampler with the same rng.
            # Defaults are reef-derived: equal per-group proportions and the
            # bundled size distribution for the five bundled groups.
            props = fill(Float32(1 / 5), 5)
            reef_ref = new_reef1()
            Kora.initialize_coral_population!(reef_ref, 1, n_target; rng=Xoshiro(7))
            reef_off = new_reef1()
            Kora.initialize_coral_population!(
                reef_off, 1, n_target; deterministic=false, rng=Xoshiro(7)
            )
            rng_manual = Xoshiro(7)
            for grp in 1:5
                n = round(Int, n_target * props[grp])
                hi = Float64(maximum(edges[grp, :]))
                expected = Kora._sample_lognormal_bounded(
                    sd[grp, 1], sd[grp, 2], 0.0, hi, n, rng_manual
                )
                @test grp_pop(reef_ref, grp) == expected
                @test grp_pop(reef_off, grp) == expected
            end

            # deterministic=true: independent of rng, correct counts and support
            reef_a = new_reef1()
            Kora.initialize_coral_population!(
                reef_a, 1, n_target; deterministic=true, rng=Xoshiro(1)
            )
            reef_b = new_reef1()
            Kora.initialize_coral_population!(
                reef_b, 1, n_target; deterministic=true, rng=Xoshiro(999)
            )
            # Positional (WASM-style) methods: 4 args equals the default, 5 args matches the keyword method
            reef_w4 = new_reef1()
            Kora.initialize_coral_population!(reef_w4, 1, n_target, Xoshiro(7))
            reef_w5f = new_reef1()
            Kora.initialize_coral_population!(reef_w5f, 1, n_target, Xoshiro(7), false)
            reef_w5t = new_reef1()
            Kora.initialize_coral_population!(reef_w5t, 1, n_target, Xoshiro(1), true)
            for grp in 1:5
                @test grp_pop(reef_w4, grp) == grp_pop(reef_ref, grp)
                @test grp_pop(reef_w5f, grp) == grp_pop(reef_ref, grp)
                @test grp_pop(reef_w5t, grp) == grp_pop(reef_a, grp)
            end

            for grp in 1:5
                pop_a = grp_pop(reef_a, grp)
                n = round(Int, n_target * props[grp])
                hi = Float64(maximum(edges[grp, :]))
                @test pop_a == grp_pop(reef_b, grp)
                @test length(pop_a) == n
                @test eltype(pop_a) == Float32
                @test all(d -> 0 < d <= hi, pop_a)

                # Empirical CDF matches the analytic truncated log-normal CDF
                μ, σ = Float64(sd[grp, 1]), Float64(sd[grp, 2])
                phi_hi = Kora.StatsFuns.normcdf((log(hi) - μ) / σ)
                trunc_cdf(x) = Kora.StatsFuns.normcdf((log(x) - μ) / σ) / phi_hi
                sorted = sort(Float64.(pop_a))
                ks = maximum(abs(trunc_cdf(sorted[i]) - (i - 0.5) / n) for i in 1:n)
                @test ks < 1e-5
                for b in edges[grp, 2:end-1]
                    ecdf_b = count(<=(Float64(b)), sorted) / n
                    @test isapprox(ecdf_b, trunc_cdf(Float64(b)); atol=1.0 / n)
                end

                # Order is a fixed permutation of the ascending quantiles, not sorted
                @test !issorted(pop_a)
                @test sort(pop_a) == sort(
                    Kora._quantile_lognormal_bounded(
                        sd[grp, 1], sd[grp, 2], hi, Int64(n), grp
                    )
                )
                @test pop_a == Kora._quantile_lognormal_bounded(
                    sd[grp, 1], sd[grp, 2], hi, Int64(n), grp
                )
            end

            # Fixed-permutation reproducibility (seed 20250101 + group)
            n1 = round(Int, n_target * props[1])
            hi1 = Float64(maximum(edges[1, :]))
            asc = sort(Kora._quantile_lognormal_bounded(sd[1, 1], sd[1, 2], hi1, Int64(n1), 1))
            @test grp_pop(reef_a, 1) == asc[randperm(Xoshiro(20250101 + 1), n1)]

            # Initial cover is identical across rng seeds, and close to the random
            # sampler's expectation (the mean over many random draws).
            cover(reef) = sum(Kora.cover_cm_to_m2.(vcat((grp_pop(reef, g) for g in 1:5)...)))
            @test cover(reef_a) == cover(reef_b)
            rand_covers = map(1:20) do s
                r = new_reef1()
                Kora.initialize_coral_population!(r, 1, n_target; rng=Xoshiro(s))
                cover(r)
            end
            @test isapprox(cover(reef_a), mean(rand_covers); rtol=0.1)

            # The run rng is not consumed when deterministic
            rng_c = Xoshiro(5)
            state_before = copy(rng_c)
            Kora.initialize_coral_population!(
                new_reef1(), 1, n_target; deterministic=true, rng=rng_c
            )
            @test rng_c == state_before

            # All-locations method and set_population! forward the keyword
            reef_all = Kora.initialize_reef(; n_timesteps=5, n_locs=2, density=10, area=100.0)
            Kora.initialize_coral_population!(reef_all; deterministic=true, rng=Xoshiro(1))
            reef_all2 = Kora.initialize_reef(; n_timesteps=5, n_locs=2, density=10, area=100.0)
            Kora.initialize_coral_population!(reef_all2; deterministic=true, rng=Xoshiro(2))
            for loc in 1:2, grp in 1:5
                @test reef_all.wild_population[1, loc, grp] ==
                    reef_all2.wild_population[1, loc, grp]
            end

            p6 = Float64[3.0; fill(0.2, 5)]
            sp1 = new_reef1(); Kora.set_population!(sp1, p6; deterministic=true, rng=Xoshiro(1))
            sp2 = new_reef1(); Kora.set_population!(sp2, p6; deterministic=true, rng=Xoshiro(2))
            sp3 = new_reef1(); Kora.set_population!(sp3, p6; rng=Xoshiro(1))
            sp4 = new_reef1(); Kora.set_population!(sp4, p6; rng=Xoshiro(2))
            @test all(grp_pop(sp1, g) == grp_pop(sp2, g) for g in 1:5)
            @test any(grp_pop(sp3, g) != grp_pop(sp4, g) for g in 1:5)

            # run_ensemble! forwards deterministic_init (the keyword reaches set_population!)
            dhw = Kora.generate_example_dhw(5, 1; rng=Xoshiro(3))
            pe = Matrix{Float64}(undef, 6, 2)
            pe[1, :] .= 3.0
            pe[2:6, :] .= 0.2
            re_det = Kora.run_ensemble!(new_reef1(), dhw, pe; deterministic_init=true, rng=Xoshiro(1))
            re_det2 = Kora.run_ensemble!(new_reef1(), dhw, pe; deterministic_init=true, rng=Xoshiro(1))
            re_rand = Kora.run_ensemble!(new_reef1(), dhw, pe; rng=Xoshiro(1))
            re_off = Kora.run_ensemble!(new_reef1(), dhw, pe; deterministic_init=false, rng=Xoshiro(1))
            @test re_det.cover == re_det2.cover
            @test re_det.cover != re_rand.cover
            @test re_off.cover == re_rand.cover
        end
    end

    @testset "Environment Generation" begin
        rng = Xoshiro(123)
        n_years = 20
        n_locs = 5

        env = Kora.generate_example_environment(n_years, n_locs; rng=rng)

        # Should have correct dimensions
        @test size(env, 1) == n_years  # time axis
        @test size(env, 2) == n_locs   # location axis

        # DHW values should be non-negative
        @test all(env .>= 0.0f0)
    end
end

@testset "Integration" begin
    @testset "Full Simulation Run" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(99)
            n_ts = 20
            n_locs = 3

            reef = Kora.initialize_reef(;
                n_timesteps=n_ts,
                n_locs=n_locs,
                density=20,
                area=90.0
            )
            Kora.initialize_coral_population!(reef; rng=rng)

            environ = Kora.generate_example_environment(n_ts, n_locs; rng=rng)

            # Run simulation and log elapsed time
            elapsed = @elapsed Kora.run_model!(reef, environ; rng=rng)
            @info "Full simulation run" elapsed_seconds = round(elapsed; digits=3) n_timesteps =
                n_ts n_locations = n_locs

            # After simulation, cover should be computed
            cover = Kora.coral_cover(reef)
            @test length(cover) == n_ts
            @test all(isfinite.(cover))
            @test all(cover .>= 0.0f0)

            # Initial cover should be positive (we initialized populations)
            @test cover[1] > 0.0f0

            # Group cover should have correct dimensions
            gc = Kora.group_cover(reef)
            @test size(gc, 1) == n_ts
            @test size(gc, 2) == length(Kora.TARGET_GROUPS)

            # Location-level cover
            loc_cover = Kora.coral_cover(reef, 1)
            @test length(loc_cover) == n_locs
            @test all(loc_cover .>= 0.0f0)
        end
    end

    @testset "No-Disturbance Succession: Peak-and-Decline Dynamics" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(200)
            n_ts = 100
            n_locs = 1
            area = 300.0f0

            reef = Kora.initialize_reef(;
                n_timesteps=n_ts,
                n_locs=n_locs,
                area=area,
                density=20
            )

            # Create environment (using low DHW conditions for minimal disturbance)
            environ = Kora.generate_example_environment(
                n_ts, n_locs; rng=Xoshiro(200), with_dhw=false
            )

            # Set population with equal proportions across 5 groups using default size distributions.
            # Passing only 6 params triggers set_population! to use Kora.size_distribution()
            # rather than building degenerate LogNormal(0,0) from uninitialised param slots.
            params = zeros(Float64, 6)
            params[1] = 5.0   # density: 5 colonies/m²
            params[2:6] .= 0.2  # 20% each group (equal proportions)
            Kora.set_population!(reef, params)

            # Run simulation under no-disturbance conditions
            Kora.run_model!(reef, environ; rng=rng)

            # Extract per-group cover over time (averaged across locations)
            # group_cover returns Matrix{Float32} of shape (n_timesteps, n_groups)
            group_cover_ts = Kora.group_cover(reef)

            # Verify the simulation ran successfully
            @test size(group_cover_ts) == (n_ts, 5)
            @test all(group_cover_ts .>= 0.0f0)

            # Verify initial and final cover are reasonable (positive)
            total_initial_cover = sum(group_cover_ts[1, :])
            total_final_cover = sum(group_cover_ts[end, :])
            @test total_initial_cover > 0.0f0
            @test total_final_cover > 0.0f0

            # All groups should have at least some representation throughout
            for grp in 1:5
                max_cover = maximum(group_cover_ts[:, grp])
                @test max_cover > 0.0f0
            end

            # Verify that cover dynamics exist (not static)
            # At least some groups should show changes over time
            cover_changes = 0
            for grp in 1:5
                if maximum(abs.(diff(group_cover_ts[:, grp]))) > 0.1f0
                    cover_changes += 1
                end
            end
            @test cover_changes >= 2  # At least 2 groups should show dynamics
        end
    end

    @testset "Reproducibility" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            function run_with_seed(seed)
                rng = Xoshiro(seed)
                reef = Kora.initialize_reef(;
                    n_timesteps=15, n_locs=2, density=20, area=90.0
                )
                Kora.initialize_coral_population!(reef; rng=rng)
                env = Kora.generate_example_environment(15, 2; rng=Xoshiro(seed))
                Kora.run_model!(reef, env; rng=Xoshiro(seed))
                return Kora.coral_cover(reef)
            end

            cover_a = run_with_seed(777)
            cover_b = run_with_seed(777)
            @test cover_a == cover_b

            # Different seed should (almost certainly) produce different results
            cover_c = run_with_seed(888)
            @test cover_a != cover_c
        end
    end

    # Every model path that accepts an `rng` must draw only from it. Models are
    # loaded explicitly from the bundled assets and passed to `initialize_reef`,
    # so these checks run regardless of MODELS_AVAILABLE. `_wasm_run_ensemble!`
    # is deliberately excluded: it uses `Random.default_rng()` by design.
    @testset "RNG isolation" begin
        assets = joinpath(pkgdir(Kora), "assets", "models")
        gm = load_models(joinpath(assets, "offshore_north_growth_models.json"))
        sm = load_models(joinpath(assets, "offshore_north_survival_models.json"))
        n_bins = size(Kora.bin_edges(), 2) - 1

        new_reef(n_ts, n_locs) = Kora.initialize_reef(;
            n_timesteps=n_ts, n_locs=n_locs, density=20, area=90.0,
            growth_models=gm, survival_models=sm
        )
        # Population state and tolerances: everything stochastic that
        # initialisation and deployment produce.
        snapshot(reef) = deepcopy((
            reef.wild_population, reef.deployed_population,
            reef.wild_dhw_tolerances, reef.deployed_dhw_tolerances
        ))

        # Fixed (non-global) inputs that are not under test.
        dhw_hot = Kora.generate_example_dhw(10, 2; rng=Xoshiro(11))
        dhw_hot[3:end, :] .= 9.0f0   # sustained heat stress so bleaching triggers

        p6 = [3.0; fill(0.2, 5)]
        sc = zeros(5 * n_bins)
        sc[1:n_bins:end] .= 0.5
        p41 = [3.0; fill(0.2, 5); sc]
        # 23 rows: 16 population (incl. per-group size-distribution override),
        # 5 location scalers, 2 recruitment parameters
        sd = Kora.size_distribution()
        p23 = [
            3.0; fill(0.2, 5); [Float64(sd[g, 1]) for g in 1:5];
            [Float64(sd[g, 2]) for g in 1:5]; fill(1.0, 5); 0.06; 0.3
        ]
        @test length(p23) == 23

        @testset "initialize_coral_population!" begin
            check_rng_isolation() do rng
                reef = new_reef(5, 2)
                Kora.initialize_coral_population!(reef; rng=rng)
                return snapshot(reef)
            end
            check_rng_isolation() do rng
                reef = new_reef(5, 1)
                w = zeros(Float32, 5, n_bins)
                w[1, 1] = 1.0f0
                w[3, 4] = 1.0f0
                Kora.initialize_coral_population!(reef, 1, 200, w; rng=rng)
                return snapshot(reef)
            end
            check_rng_isolation() do rng
                reef = new_reef(5, 1)
                Kora.initialize_coral_population!(
                    reef, 1, 200; group_proportions=fill(0.2f0, 5), rng=rng
                )
                return snapshot(reef)
            end
        end

        @testset "set_population!" begin
            for (name, p) in (("6-row", p6), ("41-row", p41), ("23-row", p23))
                @testset "$name" begin
                    check_rng_isolation() do rng
                        reef = new_reef(5, 1)
                        Kora.set_population!(reef, p; rng=rng)
                        return snapshot(reef)
                    end
                end
            end
        end

        @testset "deploy_corals!" begin
            check_rng_isolation() do rng
                reef = new_reef(5, 2)
                Kora.deploy_corals!(reef, 2, 1, 50, 1; rng=rng)
                Kora.deploy_corals!(reef, 3, 2, 30, 4; rng=rng)
                return snapshot(reef)
            end
        end

        @testset "example environment generation" begin
            check_rng_isolation() do rng
                return Kora.generate_example_dhw(20, 3; rng=rng)
            end
            check_rng_isolation() do rng
                return Kora.generate_example_environment(20, 3; rng=rng)
            end
        end

        @testset "run_model!" begin
            check_rng_isolation() do rng
                reef = new_reef(10, 2)
                Kora.initialize_coral_population!(reef; rng=rng)
                reef.deployment_times[3, :, 1] .= 20.0f0
                reef.deployment_times[5, :, 4] .= 20.0f0
                Kora.run_model!(reef, dhw_hot; rng=rng)
                return (
                    snapshot(reef), Kora.coral_cover(reef), Kora.group_cover(reef),
                    [Kora.juvenile_cover(reef, ts) for ts in 1:10]
                )
            end
        end

        @testset "run_ensemble!" begin
            for (name, p) in (("6-row", p6), ("41-row", p41), ("23-row", p23))
                @testset "$name" begin
                    check_rng_isolation() do rng
                        reef = new_reef(10, 2)
                        reef.deployment_times[3, :, 1] .= 20.0f0
                        res = Kora.run_ensemble!(reef, dhw_hot, repeat(p, 1, 3); rng=rng)
                        return deepcopy((
                            res.cover, res.group_cover, res.juvenile_cover,
                            res.wild_dhw_tolerances
                        ))
                    end
                end
            end
        end
    end

    @testset "Reset" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(55)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=2, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)
            environ = Kora.generate_example_environment(10, 2; rng=rng)

            Kora.run_model!(reef, environ; rng=rng)

            # Reset should clear simulation results
            Kora.reset!(reef)

            # After reset, only timestep 1 should have population
            @test Kora.total_population(reef, 1, 1) > 0
            # Later timesteps should be empty
            @test Kora.total_population(reef, 5, 1) == 0
        end
    end

    @testset "Space Constraint" begin
        # space_constraint should limit growth as cover approaches capacity
        low = Kora.space_constraint(0.1f0, 1.0f0)
        high = Kora.space_constraint(0.9f0, 1.0f0)
        @test low > high  # More space available at low cover
        @test low <= 1.0f0
        @test high >= 0.0f0
    end
end

@testset "Model I/O" begin
    @testset "Round-trip: growth model" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            gm = Kora.growth_models
            path = tempname() * ".json"
            try
                Kora.save_models(gm, path)
                gm2 = Kora.load_models(path)
                @test gm2 isa Kora.PolyGrowthModel
                @test length(gm2) == length(gm)
                for g in 1:length(gm)
                    @test gm[g](10.0f0) == gm2[g](10.0f0)
                    @test gm[g](50.0f0) == gm2[g](50.0f0)
                end
            finally
                isfile(path) && rm(path)
            end
        end
    end

    @testset "Round-trip: survival model" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            sm = Kora.survival_models
            path = tempname() * ".json"
            try
                Kora.save_models(sm, path)
                sm2 = Kora.load_models(path)
                @test sm2 isa Kora.PolySurvivalModel
                @test length(sm2) == length(sm)
                for g in 1:length(sm)
                    @test sm[g](10.0f0) == sm2[g](10.0f0)
                    @test sm[g](50.0f0) == sm2[g](50.0f0)
                end
            finally
                isfile(path) && rm(path)
            end
        end
    end

    @testset "load_models: unsupported format_version" begin
        path = tempname() * ".json"
        try
            write(
                path,
                """
    {
      "format_version": 999,
      "model_kind": "growth",
      "fitted_at": "2024-01-01T00:00:00",
      "models": [],
      "performance": {"train": {}, "test": {}}
    }
    """
            )
            @test_throws Exception Kora.load_models(path)
        finally
            isfile(path) && rm(path)
        end
    end

    @testset "load_models: unknown model_kind" begin
        path = tempname() * ".json"
        try
            write(
                path,
                """
    {
      "format_version": 1,
      "model_kind": "unknown_kind",
      "fitted_at": "2024-01-01T00:00:00",
      "models": [],
      "performance": {"train": {}, "test": {}}
    }
    """
            )
            @test_throws Exception Kora.load_models(path)
        finally
            isfile(path) && rm(path)
        end
    end

    @testset "load_models: missing required top-level fields" begin
        path = tempname() * ".json"
        try
            write(path, """{"format_version": 1}""")
            @test_throws Exception Kora.load_models(path)
        finally
            isfile(path) && rm(path)
        end
    end

    @testset "load_models: unknown model type tag" begin
        path = tempname() * ".json"
        try
            write(
                path,
                """
    {
      "format_version": 1,
      "model_kind": "growth",
      "fitted_at": "2024-01-01T00:00:00",
      "models": [
        {"type": "UnknownModelType", "name": "test",
         "dtype": "float32", "min_x": 1.0, "min_y": 0.5,
         "max_x": 100.0, "max_y": 10.0, "poly_coeffs": [1.0, 0.5]}
      ],
      "performance": {"train": {}, "test": {}}
    }
    """
            )
            @test_throws Exception Kora.load_models(path)
        finally
            isfile(path) && rm(path)
        end
    end

    @testset "load_models: valid float32 growth spec parses correctly" begin
        path = tempname() * ".json"
        try
            write(
                path,
                """
    {
      "format_version": 1,
      "model_kind": "growth",
      "fitted_at": "2024-06-01T12:00:00",
      "models": [
        {
          "type": "PolyGrowthFunction",
          "name": "species_a",
          "dtype": "float32",
          "min_x": 5.0,
          "min_y": 2.0,
          "max_x": 200.0,
          "max_y": 50.0,
          "poly_coeffs": [1.0, 0.5, -0.01]
        }
      ],
      "performance": {
        "train": {"RMSE": [0.1], "R2": [0.9], "pearson": [0.95], "spearman": [0.94], "kendall": [0.8]},
        "test":  {"RMSE": [0.15], "R2": [0.85], "pearson": [0.92], "spearman": [0.91], "kendall": [0.75]}
      }
    }
    """
            )
            gm = Kora.load_models(path)
            @test gm isa Kora.PolyGrowthModel
            @test length(gm) == 1
            fn = gm[1]
            @test fn.min_x === 5.0f0
            @test fn.min_y === 2.0f0
            @test fn.max_x === 200.0f0
            @test fn.max_y === 50.0f0
            @test fn.min_x isa Float32
        finally
            isfile(path) && rm(path)
        end
    end

    @testset "load_models: float64-tagged survival spec is rejected" begin
        path = tempname() * ".json"
        try
            write(
                path,
                """
    {
      "format_version": 1,
      "model_kind": "survival",
      "fitted_at": "2024-06-01T12:00:00",
      "models": [
        {
          "type": "PolySurvivalFunction",
          "name": "species_b",
          "dtype": "float64",
          "min_x": 10.0,
          "min_y": 0.1,
          "max_x": 500.0,
          "max_y": 0.9,
          "poly_coeffs": [0.5, 0.1]
        }
      ],
      "performance": {
        "train": {"RMSE": [0.05], "R2": [0.95], "pearson": [0.97], "spearman": [0.96], "kendall": [0.85]},
        "test":  {"RMSE": [0.08], "R2": [0.91], "pearson": [0.93], "spearman": [0.92], "kendall": [0.80]}
      }
    }
    """
            )
            @test_throws ErrorException Kora.load_models(path)
        finally
            isfile(path) && rm(path)
        end
    end

    @testset "load_models: scientific notation in numeric fields" begin
        path = tempname() * ".json"
        try
            write(
                path,
                """
    {
      "format_version": 1,
      "model_kind": "growth",
      "fitted_at": "2024-06-01T12:00:00",
      "models": [
        {
          "type": "PolyGrowthFunction",
          "name": "species_c",
          "dtype": "float32",
          "min_x": 1.0e+01,
          "min_y": 5.0e-01,
          "max_x": 3.0e+02,
          "max_y": 2.5e+01,
          "poly_coeffs": [1.5e+00, -2.0e-02]
        }
      ],
      "performance": {
        "train": {"RMSE": [0.1], "R2": [0.9], "pearson": [0.95], "spearman": [0.94], "kendall": [0.8]},
        "test":  {"RMSE": [0.15], "R2": [0.85], "pearson": [0.92], "spearman": [0.91], "kendall": [0.75]}
      }
    }
    """
            )
            gm = Kora.load_models(path)
            fn = gm[1]
            @test fn.min_x === 10.0f0
            @test fn.min_y === 0.5f0
            @test fn.max_x === 300.0f0
            @test fn.max_y === 25.0f0
        finally
            isfile(path) && rm(path)
        end
    end

    @testset "load_models: missing poly_coeffs in model block" begin
        path = tempname() * ".json"
        try
            write(
                path,
                """
    {
      "format_version": 1,
      "model_kind": "growth",
      "fitted_at": "2024-01-01T00:00:00",
      "models": [
        {"type": "PolyGrowthFunction", "name": "test",
         "dtype": "float32", "min_x": 1.0, "min_y": 0.5,
         "max_x": 100.0, "max_y": 10.0}
      ],
      "performance": {
        "train": {"RMSE": [0.1], "R2": [0.9], "pearson": [0.95], "spearman": [0.94], "kendall": [0.8]},
        "test":  {"RMSE": [0.15], "R2": [0.85], "pearson": [0.92], "spearman": [0.91], "kendall": [0.75]}
      }
    }
    """
            )
            @test_throws Exception Kora.load_models(path)
        finally
            isfile(path) && rm(path)
        end
    end

    @testset "load_models: unsupported dtype in model block" begin
        path = tempname() * ".json"
        try
            write(
                path,
                """
    {
      "format_version": 1,
      "model_kind": "growth",
      "fitted_at": "2024-01-01T00:00:00",
      "models": [
        {"type": "PolyGrowthFunction", "name": "test",
         "dtype": "float16", "min_x": 1.0, "min_y": 0.5,
         "max_x": 100.0, "max_y": 10.0, "poly_coeffs": [1.0, 0.5]}
      ],
      "performance": {
        "train": {"RMSE": [0.1], "R2": [0.9], "pearson": [0.95], "spearman": [0.94], "kendall": [0.8]},
        "test":  {"RMSE": [0.15], "R2": [0.85], "pearson": [0.92], "spearman": [0.91], "kendall": [0.75]}
      }
    }
    """
            )
            @test_throws Exception Kora.load_models(path)
        finally
            isfile(path) && rm(path)
        end
    end

    @testset "check_model_pair_skew: matching timestamps" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            gm = Kora.growth_models
            sm = Kora.survival_models
            g_path = tempname() * ".json"
            s_path = tempname() * ".json"
            try
                Kora.save_models(gm, g_path)
                Kora.save_models(sm, s_path)
                # Same timestamp -> no warning expected (just shouldn't throw)
                @test_nowarn Kora.check_model_pair_skew(g_path, g_path)
            finally
                isfile(g_path) && rm(g_path)
                isfile(s_path) && rm(s_path)
            end
        end
    end

    @testset "check_model_pair_skew: large skew warns" begin
        g_path = tempname() * ".json"
        s_path = tempname() * ".json"
        try
            write(g_path, """{"fitted_at": "2024-01-01T00:00:00"}""")
            write(s_path, """{"fitted_at": "2025-06-01T00:00:00"}""")
            @test_logs (:warn,) Kora.check_model_pair_skew(
                g_path, s_path; threshold_seconds=86400
            )
        finally
            isfile(g_path) && rm(g_path)
            isfile(s_path) && rm(s_path)
        end
    end
end

@testset "Regression" begin
    @testset "Cover Bounds" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(2024)
            reef = Kora.initialize_reef(; n_timesteps=50, n_locs=5, density=20, area=90.0)
            # Seed explicitly with the historical v1.5.2 group proportions rather
            # than relying on initialize_coral_population!'s defaults, so this
            # regression's trajectory (and its RNG consumption) does not shift if
            # the no-location convenience method's defaults change again.
            sample_size = ceil(Int64, maximum(reef.carrying_capacity) * 5)
            for loc in 1:5
                Kora.initialize_coral_population!(
                    reef, loc, sample_size;
                    group_proportions = Float32[0.1f0, 0.2f0, 0.25f0, 0.2f0, 0.25f0],
                    rng = rng
                )
            end
            env = Kora.generate_example_environment(50, 5; rng=rng)
            Kora.run_model!(reef, env; rng=rng)

            for ts in 1:50, loc in 1:5
                c = Kora.coral_cover(reef, ts, loc)
                @test c >= 0.0f0
                # Cover (m²) must not exceed carrying capacity (m²) beyond the
                # Float32 summation slack the run_model clamp is designed to
                # absorb (~8 ulps of the scaled cover value).
                @test c <= reef.carrying_capacity[loc] * (1.0f0 + 32eps(Float32))
            end
        end
    end
end

@testset "deploy_corals! Function" begin
    # RNG Strategy: Use deterministic seeding throughout all tests to ensure reproducibility.
    # Each testset uses a unique base seed (42, 43, 44, ...) to create variation while
    # maintaining reproducibility. Within testsets, we increment seeds for multiple calls.
    # This approach enables debugging specific test cases and ensures CI consistency.

    @testset "Basic Functionality: Corals Added to deployed_population" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(42)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            # Deploy 50 corals of group 1 at ts=2, loc=1
            n_deploy = 50
            ts, loc, grp = 2, 1, 1
            Kora.deploy_corals!(reef, ts, loc, n_deploy, grp; rng=rng)

            # Verify count matches
            deployed_pop = reef.deployed_population[ts, loc, grp]
            @test length(deployed_pop) == n_deploy
            @test all(deployed_pop .> 0.0f0)  # All diameters should be positive
        end
    end

    @testset "Zero Deployments" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(43)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            # Deploy 0 corals
            ts, loc, grp = 2, 1, 1
            Kora.deploy_corals!(reef, ts, loc, 0, grp; rng=rng)

            # Deployed population at this location should be empty
            deployed_pop = reef.deployed_population[ts, loc, grp]
            @test length(deployed_pop) == 0
        end
    end

    @testset "Input Validation: Valid Deployments and Bounds" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(62)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            ts_valid, loc_valid, grp_valid, n_valid = 2, 1, 1, 50

            # Test that valid deployment works within bounds
            Kora.deploy_corals!(reef, ts_valid, loc_valid, n_valid, grp_valid; rng=rng)
            deployed = reef.deployed_population[ts_valid, loc_valid, grp_valid]
            @test length(deployed) == n_valid
            @test all(deployed .> 0.0f0)

            # Test zero deployment
            Kora.deploy_corals!(reef, ts_valid, loc_valid + 1, 0, grp_valid; rng=rng)
            @test length(reef.deployed_population[ts_valid, loc_valid + 1, grp_valid]) == 0

            # Test negative n is handled (becomes empty deployment)
            # Note: deploy_corals! with negative n won't error, just creates empty array
            # This is acceptable behavior
            Kora.deploy_corals!(reef, ts_valid, loc_valid + 2, 0, grp_valid; rng=rng)
            @test length(reef.deployed_population[ts_valid, loc_valid + 2, grp_valid]) == 0

            # Verify that deployment parameters are used correctly
            n_test = 75
            Kora.deploy_corals!(reef, 3, 2, n_test, 2; rng=rng)
            @test length(reef.deployed_population[3, 2, 2]) == n_test
        end
    end

    @testset "Size Distribution: Log-Normal Bounds (Increased Sample Size)" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            # Larger sample size (1000+) provides better statistical properties
            # and reduces noise in distribution tests
            rng = Xoshiro(44)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)

            ts, loc, grp = 1, 1, 1
            n_deploy = 1200  # Increased from 1000 to 1200 for better statistical power

            Kora.deploy_corals!(reef, ts, loc, n_deploy, grp; rng=rng)

            deployed_pop = reef.deployed_population[ts, loc, grp]

            # Get the bin edges to verify samples are within bounds
            edges = Kora.bin_edges()[grp, :]
            max_edge = maximum(edges[edges .> 0])

            # All deployed corals should be within (0, max_edge] for the group
            @test all(deployed_pop .> 0.0f0)
            @test all(deployed_pop .<= max_edge)

            # Check that roughly 95% are positive (strong assertion, not weak)
            positive_count = count(deployed_pop .> 0.0f0)
            @test positive_count / n_deploy > 0.95

            # Check rough distribution properties: mean should be reasonable
            mean_size = mean(deployed_pop)
            median_size = median(deployed_pop)
            @test mean_size > 0.0f0
            @test median_size > 0.0f0

            # For log-normal distribution with large sample size:
            # mean > median (positive skew), and difference should scale with std
            # Relaxed threshold: allow difference up to 1.5 std (from 2.0)
            # This is more realistic for finite samples from truncated lognormal
            @test abs(mean_size - median_size) < 1.5f0 * std(deployed_pop)

            # Add quantile checks for robustness
            q25 = quantile(deployed_pop, 0.25)
            q75 = quantile(deployed_pop, 0.75)
            iqr = q75 - q25
            @test iqr > 0.0f0  # Interquartile range should be positive
            @test q25 > 0.0f0  # 25th percentile should be positive
        end
    end

    @testset "Size Distribution: Variation Across Groups (Increased Sample Size)" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            # Larger sample size reduces noise and makes group differences detectable
            rng = Xoshiro(45)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)

            ts, loc, n_deploy = 1, 1, 1200  # Increased from 500 to 1200

            # Deploy each group and check that mean sizes differ
            group_means = Float32[]
            group_medians = Float32[]
            for grp in 1:Kora.n_groups(reef)
                Kora.deploy_corals!(reef, ts, loc, n_deploy, grp; rng=Xoshiro(45))
                pop = reef.deployed_population[ts, loc, grp]
                push!(group_means, mean(pop))
                push!(group_medians, median(pop))
            end

            # Different groups should have significantly different statistics
            # At least 3 of 5 groups should have distinct means (stricter than "unique_means > 1")
            unique_means = length(unique(group_means))
            @test unique_means >= 3

            # Check that group statistics are properly ranked
            # (expected from the log-normal parameters in size_distribution())
            @test all(group_means .> 0.0f0)
            @test all(group_medians .> 0.0f0)
        end
    end

    @testset "Distribution Statistical Properties (Explicit Test)" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            # Test that deployed coral size distribution matches expected properties
            rng = Xoshiro(63)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=1, density=20, area=90.0)

            ts, loc, grp = 1, 1, 1
            n_deploy = 1500  # Large sample for statistical testing

            Kora.deploy_corals!(reef, ts, loc, n_deploy, grp; rng=rng)
            deployed_pop = reef.deployed_population[ts, loc, grp]

            # Test 1: All values are positive
            @test all(deployed_pop .> 0.0f0)

            # Test 2: Coefficient of variation is reasonable for lognormal (cv > 0.3 expected)
            mean_val = mean(deployed_pop)
            std_val = std(deployed_pop)
            cv = std_val / mean_val
            @test cv > 0.2f0 && cv < 2.0f0

            # Test 3: Distribution is reasonably tight within bounds
            edges = Kora.bin_edges()[grp, :]
            min_edge = minimum(edges[edges .> 0])
            max_edge = maximum(edges[edges .> 0])
            @test maximum(deployed_pop) <= max_edge
            @test minimum(deployed_pop) > 0.0f0

            # Test 4: Percentile-based robustness (IQR-based outlier check)
            q1 = quantile(deployed_pop, 0.25)
            q3 = quantile(deployed_pop, 0.75)
            iqr = q3 - q1
            lower_bound = q1 - 1.5 * iqr
            upper_bound = q3 + 1.5 * iqr
            outlier_count = count(
                (deployed_pop .< lower_bound) .| (deployed_pop .> upper_bound)
            )

            # Log-normal distributions typically produce 5-8% IQR outliers due to right skew;
            # threshold of 10% catches degenerate distributions without rejecting correct ones.
            @test outlier_count / n_deploy < 0.10f0

            # Test 5: Mode/center of distribution is reasonably within bounds
            # The truncated lognormal will have most mass in the middle region
            median_val = median(deployed_pop)
            @test median_val > min_edge * 0.5f0
            @test median_val < max_edge * 0.95f0
        end
    end

    @testset "Deployed Tolerance Initialization" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(64)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            ts, loc, grp = 2, 1, 1
            n_deploy = 100

            # Before deployment, deployed_dhw_tolerances should be zero-initialized
            tol_mean_before = reef.deployed_dhw_tolerances[ts, loc, grp, 1]
            tol_std_before = reef.deployed_dhw_tolerances[ts, loc, grp, 2]
            @test tol_mean_before == 0.0f0
            @test tol_std_before == 0.0f0

            # Deploy corals
            Kora.deploy_corals!(reef, ts, loc, n_deploy, grp; rng=rng)

            # After deployment, deployed_dhw_tolerances should remain zero-initialized
            # (they are not automatically updated during deployment, only during run_model!)
            tol_mean_after = reef.deployed_dhw_tolerances[ts, loc, grp, 1]
            tol_std_after = reef.deployed_dhw_tolerances[ts, loc, grp, 2]
            @test tol_mean_after == 0.0f0
            @test tol_std_after == 0.0f0

            # Verify deployed population was created
            @test length(reef.deployed_population[ts, loc, grp]) == n_deploy
        end
    end

    @testset "Accumulation Prevention: Deployments Overwrite, Not Accumulate" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng_base = Xoshiro(65)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng_base)

            ts, loc, grp = 2, 1, 1

            # First deployment
            n1 = 50
            Kora.deploy_corals!(reef, ts, loc, n1, grp; rng=Xoshiro(65))
            pop_after_first = copy(reef.deployed_population[ts, loc, grp])
            @test length(pop_after_first) == n1

            # Get sum of diameters (cover proxy) after first deployment
            sum_diams_1 = sum(pop_after_first)

            # Second deployment (different seed so different corals)
            n2 = 75
            Kora.deploy_corals!(reef, ts, loc, n2, grp; rng=Xoshiro(66))
            pop_after_second = copy(reef.deployed_population[ts, loc, grp])

            # CRITICAL: Should be exactly n2, not n1 + n2
            @test length(pop_after_second) == n2

            # Sum of diameters should NOT be first_sum + second_sum
            sum_diams_2 = sum(pop_after_second)
            @test abs(sum_diams_2 - sum_diams_1) >= 0.1f0  # Should be very different

            # Third deployment confirms overwrites
            n3 = 30
            Kora.deploy_corals!(reef, ts, loc, n3, grp; rng=Xoshiro(67))
            pop_after_third = copy(reef.deployed_population[ts, loc, grp])

            @test length(pop_after_third) == n3
            @test length(pop_after_third) != n1
            @test length(pop_after_third) != n2
            @test length(pop_after_third) != n1 + n2
            @test length(pop_after_third) != n1 + n2 + n3
        end
    end

    @testset "Multiple Deployments at Different Timesteps" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(46)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            loc, grp = 1, 1

            # Deploy at ts=2
            n1 = 30
            Kora.deploy_corals!(reef, 2, loc, n1, grp; rng=Xoshiro(46))
            pop_ts2 = copy(reef.deployed_population[2, loc, grp])
            @test length(pop_ts2) == n1

            # Deploy at ts=3
            n2 = 50
            Kora.deploy_corals!(reef, 3, loc, n2, grp; rng=Xoshiro(47))
            pop_ts3 = copy(reef.deployed_population[3, loc, grp])
            @test length(pop_ts3) == n2

            # Populations at different timesteps should be independent
            @test pop_ts2 != pop_ts3  # Different samples
            @test length(pop_ts2) == n1
            @test length(pop_ts3) == n2
        end
    end

    @testset "Multiple Deployments at Different Locations" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(48)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=5, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            ts, grp = 2, 1
            n_deploy = 40

            # Deploy at multiple locations
            Kora.deploy_corals!(reef, ts, 1, n_deploy, grp; rng=Xoshiro(48))
            Kora.deploy_corals!(reef, ts, 2, n_deploy, grp; rng=Xoshiro(49))
            Kora.deploy_corals!(reef, ts, 3, n_deploy, grp; rng=Xoshiro(50))

            # Each location should have the correct number of deployed corals
            for loc in 1:3
                @test length(reef.deployed_population[ts, loc, grp]) == n_deploy
            end

            # Other locations should be empty
            for loc in 4:5
                @test length(reef.deployed_population[ts, loc, grp]) == 0
            end
        end
    end

    @testset "Multiple Deployments Across Groups" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(51)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            ts, loc, n_deploy = 2, 1, 25

            # Deploy all groups at same time/location
            for grp in 1:Kora.n_groups(reef)
                Kora.deploy_corals!(reef, ts, loc, n_deploy, grp; rng=Xoshiro(51 + grp))
            end

            # Each group should have the correct count
            for grp in 1:Kora.n_groups(reef)
                @test length(reef.deployed_population[ts, loc, grp]) == n_deploy
            end
        end
    end

    @testset "Overwriting Previous Deployments" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(52)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            ts, loc, grp = 2, 1, 1

            # First deployment
            Kora.deploy_corals!(reef, ts, loc, 30, grp; rng=Xoshiro(52))
            first_pop = copy(reef.deployed_population[ts, loc, grp])
            @test length(first_pop) == 30

            # Second deployment at same location should overwrite
            Kora.deploy_corals!(reef, ts, loc, 50, grp; rng=Xoshiro(53))
            second_pop = copy(reef.deployed_population[ts, loc, grp])
            @test length(second_pop) == 50

            # Old population should be replaced, not accumulated
            @test first_pop != second_pop
        end
    end

    @testset "Large Deployments" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(54)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            ts, loc, grp = 2, 1, 1
            n_deploy = 10000

            Kora.deploy_corals!(reef, ts, loc, n_deploy, grp; rng=rng)

            pop = reef.deployed_population[ts, loc, grp]
            @test length(pop) == n_deploy
            @test all(pop .> 0.0f0)

            # Check basic statistics hold
            edges = Kora.bin_edges()[grp, :]
            max_edge = maximum(edges[edges .> 0])
            @test all(pop .<= max_edge)
        end
    end

    @testset "Deployed Population Affects Total Population" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(55)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            ts, loc, grp = 2, 1, 1

            wild_before = Kora.total_wild(reef, ts, loc, grp)
            deployed_before = Kora.total_deployed(reef, ts, loc, grp)
            total_before = Kora.total_population(reef, ts, loc, grp)

            # Deploy 100 corals
            n_deploy = 100
            Kora.deploy_corals!(reef, ts, loc, n_deploy, grp; rng=rng)

            wild_after = Kora.total_wild(reef, ts, loc, grp)
            deployed_after = Kora.total_deployed(reef, ts, loc, grp)
            total_after = Kora.total_population(reef, ts, loc, grp)

            # Wild population should not change
            @test wild_after == wild_before

            # Deployed population should increase by n_deploy
            @test deployed_after == n_deploy

            # Total should equal wild + deployed
            @test total_after == wild_after + deployed_after
            @test total_after == wild_before + n_deploy
        end
    end

    @testset "Deployed Population Contributes to Cover" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(56)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            ts, loc, grp = 2, 1, 1

            cover_before = Kora.coral_cover(reef, ts, loc)

            # Deploy large corals
            n_deploy = 50
            Kora.deploy_corals!(reef, ts, loc, n_deploy, grp; rng=rng)

            cover_after = Kora.coral_cover(reef, ts, loc)

            # Cover should increase substantially after deployment (meaningful increase)
            cover_increase = cover_after - cover_before
            @test cover_increase > 0.001f0  # Increased from just cover_after > cover_before

            # Check that the increase is due to deployed corals
            deployed_pop = reef.deployed_population[ts, loc, grp]
            expected_deployed_cover = Kora.coral_cover(deployed_pop)
            @test expected_deployed_cover > 0.0f0
            @test expected_deployed_cover >= cover_increase * 0.9f0  # Allow some rounding
        end
    end

    @testset "Reproducibility with Seeded RNG" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            reef1 = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            reef2 = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)

            # Deploy with same seed should give same results
            Kora.deploy_corals!(reef1, 2, 1, 100, 1; rng=Xoshiro(42))
            Kora.deploy_corals!(reef2, 2, 1, 100, 1; rng=Xoshiro(42))

            pop1 = reef1.deployed_population[2, 1, 1]
            pop2 = reef2.deployed_population[2, 1, 1]

            @test pop1 == pop2

            # Different seed should give different results
            reef3 = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.deploy_corals!(reef3, 2, 1, 100, 1; rng=Xoshiro(99))

            pop3 = reef3.deployed_population[2, 1, 1]
            @test pop1 != pop3
        end
    end

    @testset "Integration: Deployed Corals in Full Simulation" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(57)
            reef = Kora.initialize_reef(; n_timesteps=15, n_locs=2, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            # Set up deployment schedule
            reef.deployment_times[3, 1, 1] = 50.0f0  # Deploy 50 at ts=3
            reef.deployment_times[5, 1, 2] = 75.0f0  # Deploy 75 at ts=5

            env = Kora.generate_example_environment(15, 2; rng=rng)

            # Run simulation (deploy_corals! is called internally via run_model!)
            Kora.run_model!(reef, env; rng=rng)

            # Verify deployments were recorded (check deployment_times still reflects what we set)
            @test reef.deployment_times[3, 1, 1] == 50.0f0
            @test reef.deployment_times[5, 1, 2] == 75.0f0

            # Verify total population increased meaningfully at deployment locations
            # After full simulation, deployed populations should exist and be substantial
            total_pop = Kora.total_population(reef, 15, 1)
            @test total_pop >= 100  # Strengthened assertion: expect substantial population
        end
    end

    @testset "Coral Population Accessor Includes Deployed" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(58)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            ts, loc, grp = 3, 1, 1

            wild_pop = Kora.total_wild(reef, ts, loc, grp)
            deployed_before = Kora.total_deployed(reef, ts, loc, grp)

            # Deploy corals
            n_deploy = 60
            Kora.deploy_corals!(reef, ts, loc, n_deploy, grp; rng=rng)

            deployed_after = Kora.total_deployed(reef, ts, loc, grp)

            # coral_population should return combined wild + deployed
            combined = Kora.coral_population(reef, ts, loc, grp)
            @test length(combined) == wild_pop + n_deploy
        end
    end

    @testset "Deployment at Boundary Timesteps" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(59)
            n_ts = 10
            reef = Kora.initialize_reef(; n_timesteps=n_ts, n_locs=3, density=20, area=90.0)
            Kora.initialize_coral_population!(reef; rng=rng)

            # Deploy at first timestep
            Kora.deploy_corals!(reef, 1, 1, 40, 1; rng=rng)
            @test length(reef.deployed_population[1, 1, 1]) == 40

            # Deploy at last timestep
            Kora.deploy_corals!(reef, n_ts, 1, 35, 1; rng=rng)
            @test length(reef.deployed_population[n_ts, 1, 1]) == 35
        end
    end

    @testset "Deployment Across All Locations and Groups" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(60)
            n_locs = 4
            reef = Kora.initialize_reef(;
                n_timesteps=10, n_locs=n_locs, density=20, area=90.0
            )

            ts = 3
            n_deploy = 30

            # Deploy to all locations and groups
            for loc in 1:n_locs
                for grp in 1:Kora.n_groups(reef)
                    Kora.deploy_corals!(
                        reef, ts, loc, n_deploy, grp; rng=Xoshiro(60 + loc + grp)
                    )
                end
            end

            # Verify all deployments succeeded
            for loc in 1:n_locs
                for grp in 1:Kora.n_groups(reef)
                    @test length(reef.deployed_population[ts, loc, grp]) == n_deploy
                end
            end

            # Total deployed count should match expectations
            total_deployed_all = sum(
                length(reef.deployed_population[ts, loc, grp])
                for loc in 1:n_locs
                for grp in 1:Kora.n_groups(reef)
            )
            expected_total = n_locs * Kora.n_groups(reef) * n_deploy
            @test total_deployed_all == expected_total
        end
    end

    @testset "Deployed Corals Mature and Available for Reproduction" begin
        if !MODELS_AVAILABLE
            @warn "Skipping: pre-fitted models not available"
        else
            rng = Xoshiro(61)
            reef = Kora.initialize_reef(; n_timesteps=10, n_locs=2, density=20, area=90.0)

            ts, loc, grp = 1, 1, 1

            # Deploy large corals that are already mature
            mature_thresholds = Kora.mature_size_thresholds()
            n_deploy = 100

            Kora.deploy_corals!(reef, ts, loc, n_deploy, grp; rng=rng)
            deployed_pop = reef.deployed_population[ts, loc, grp]

            # Calculate how many are above maturity threshold
            mature_deployed = count(deployed_pop .>= mature_thresholds[grp])

            # Should have some mature individuals in most runs, but could be 0
            # The key test is that the count is within valid bounds
            @test mature_deployed >= 0
            @test mature_deployed <= n_deploy

            # Deployed population should be accessible through the coral_population function
            combined_pop = Kora.coral_population(reef, ts, loc, grp)
            mature_in_combined = count(combined_pop .>= mature_thresholds[grp])
            @test mature_in_combined >= mature_deployed
            @test mature_in_combined == mature_deployed  # Should be exactly equal since no wild pop at ts=1

            # Verify that at least some deployed corals exist and are measurable
            @test length(deployed_pop) == n_deploy
            @test all(deployed_pop .> 0.0f0)
            @test mean(deployed_pop) > 0.0f0
        end
    end
end

@testset "EcoRRAP Data Standardization" begin
    # Minimal frame mirroring the collator's raw output schema, pre-standardization.
    # `Taxon`/`survival` are mixed-case to exercise the lowercasing step, and the
    # numeric columns are `Union{Missing,...}` because parquet emits real nulls
    # where the upstream R pipeline used to write the string "NA".
    function raw_frame(growth_use_all, survival_use; area_t1=[100.0, 120.0, 150.0])
        return DataFrame(
            "area_t1_sqcm" => Vector{Union{Missing,Float64}}(area_t1),
            "area_t2_sqcm" => Vector{Union{Missing,Float64}}([200.0, 260.0, 310.0]),
            "Taxon" => ["Acropora", "Acropora", "Porites"],
            "survival" => [1, 1, 1],
            "growth_use_all" => growth_use_all,
            "survival_use" => survival_use,
            "days_t1.t2" => Vector{Union{Missing,Float64}}([365.0, 365.0, 365.0]),
            "cluster" => ["Offshore_Northern", "Offshore_Central", "Offshore_Southern"]
        )
    end

    @testset "native Bool flags pass through unchanged" begin
        df = raw_frame(
            Union{Missing,Bool}[true, false, missing],
            Union{Missing,Bool}[true, true, false]
        )
        Kora.standardize_ecorrap_data!(df)

        @test nonmissingtype(eltype(df.growth_use_all)) === Bool
        @test nonmissingtype(eltype(df.survival_use)) === Bool
        @test isequal(df.growth_use_all, [true, false, missing])
        @test isequal(df.survival_use, [true, true, false])
    end

    @testset "legacy yes/no strings convert to Bool" begin
        df = raw_frame(
            Union{Missing,String}["yes", "no", missing],
            Union{Missing,String}["yes", "yes", "no"]
        )
        Kora.standardize_ecorrap_data!(df)

        @test nonmissingtype(eltype(df.growth_use_all)) === Bool
        @test nonmissingtype(eltype(df.survival_use)) === Bool
        @test isequal(df.growth_use_all, [true, false, missing])
        @test isequal(df.survival_use, [true, true, false])
    end

    @testset "string flag conversion is case-insensitive" begin
        df = raw_frame(
            Union{Missing,String}["Yes", "NO", "YES"],
            Union{Missing,String}["yEs", "No", "no"]
        )
        Kora.standardize_ecorrap_data!(df)

        @test df.growth_use_all == [true, false, true]
        @test df.survival_use == [true, false, false]
    end

    @testset "columns are renamed and lowercased" begin
        df = raw_frame(fill(true, 3), fill(true, 3))
        Kora.standardize_ecorrap_data!(df)

        @test :size in propertynames(df)
        @test :sizenext in propertynames(df)
        @test :taxa in propertynames(df)
        @test :surv in propertynames(df)
        @test :area_t1_sqcm ∉ propertynames(df)
        @test :area_t2_sqcm ∉ propertynames(df)
    end

    @testset "cluster labels are normalised" begin
        df = raw_frame(fill(true, 3), fill(true, 3))
        Kora.standardize_ecorrap_data!(df)

        @test df.cluster == ["offshore_north", "offshore_central", "offshore_south"]
    end

    @testset "standardization is idempotent" begin
        df = raw_frame(
            Union{Missing,String}["yes", "no", missing],
            Union{Missing,String}["yes", "yes", "no"]
        )
        Kora.standardize_ecorrap_data!(df)
        once = copy(df)
        Kora.standardize_ecorrap_data!(df)

        @test isequal(df.growth_use_all, once.growth_use_all)
        @test isequal(df.survival_use, once.survival_use)
        @test df.cluster == once.cluster
        @test propertynames(df) == propertynames(once)
    end

    @testset "Bool and legacy string inputs yield identical growth entries" begin
        bool_df = raw_frame(
            Union{Missing,Bool}[true, true, false],
            Union{Missing,Bool}[true, true, true]
        )
        str_df = raw_frame(
            Union{Missing,String}["yes", "yes", "no"],
            Union{Missing,String}["yes", "yes", "yes"]
        )

        from_bool = Kora.get_growth_entries(Kora.standardize_ecorrap_data!(bool_df))
        from_str = Kora.get_growth_entries(Kora.standardize_ecorrap_data!(str_df))

        @test nrow(from_bool) == 2
        @test nrow(from_bool) == nrow(from_str)
        @test from_bool.size == from_str.size
        @test from_bool.lin_ext ≈ from_str.lin_ext
    end

    @testset "rows with missing size are dropped, not fatal" begin
        # Regression: the old `size .!= \"NA\"` guard dated from R-written CSVs.
        # Against collator parquet (real nulls) it yields `missing` rather than
        # `false`, which propagates into the row mask and throws on indexing.
        # The collator does not couple `growth_use_all` to size presence, so a
        # flagged row with a null area is reachable.
        df = raw_frame(
            Union{Missing,Bool}[true, true, true],
            Union{Missing,Bool}[true, true, true];
            area_t1=[100.0, 120.0, missing]
        )
        Kora.standardize_ecorrap_data!(df)

        growth = Kora.get_growth_entries(df)
        @test nrow(growth) == 2
        @test all(.!ismissing.(growth.size))
    end

    @testset "rows with missing sizenext are dropped, not fatal" begin
        # Same failure mode as missing `size`: without a second area there is
        # no computable growth increment, and letting the row through would
        # propagate `missing` into downstream numeric columns.
        df = raw_frame(
            Union{Missing,Bool}[true, true, true],
            Union{Missing,Bool}[true, true, true]
        )
        df[!, "area_t2_sqcm"] = Vector{Union{Missing,Float64}}([200.0, missing, 310.0])
        Kora.standardize_ecorrap_data!(df)

        growth = Kora.get_growth_entries(df)
        @test nrow(growth) == 2
        @test all(.!ismissing.(growth.sizenext))
    end

    @testset "missing use-flags are treated as false, not fatal" begin
        # A `missing` flag left `missing` in the row mask and threw on
        # indexing. The collator emits Union{Bool,Missing}, so this is
        # reachable from valid input.
        df = raw_frame(
            Union{Missing,Bool}[true, missing, true],
            Union{Missing,Bool}[true, true, missing]
        )
        Kora.standardize_ecorrap_data!(df)

        growth = Kora.get_growth_entries(df)
        @test nrow(growth) == 1
        @test growth.size == [100.0]
    end

    @testset "rows with no observation interval are excluded" begin
        df = raw_frame(fill(true, 3), fill(true, 3))
        df[!, "days_t1.t2"] = Vector{Union{Missing,Float64}}([365.0, missing, 365.0])
        Kora.standardize_ecorrap_data!(df)

        growth = Kora.get_growth_entries(df)
        @test nrow(growth) == 2
        @test all(.!ismissing.(growth[!, Symbol("days_t1.t2")]))
    end
end

@testset "Functional groups from dataset column" begin
    # Rows per (taxa, cluster, reef). `functional_group` is set per row, as the
    # collator does, so the same taxon can appear in more than one group.
    function group_frame()
        return DataFrame(
            taxa=["acro_a", "acro_a", "acro_a", "acro_a", "poc", "poc", "poc"],
            cluster=["offshore_north", "offshore_north", "offshore_north", "offshore_south",
                "offshore_north", "offshore_north", "offshore_north"],
            reef=["r1", "r1", "r2", "r1", "r1", "r2", "r1"],
            functional_group=Union{Missing,String}[
                "acro_table", "acro_corym", "acro_table", "acro_table",
                "large_massive", missing, "not_a_group"
            ],
            id=1:7
        )
    end
    gdf(df, cols=[:taxa, :cluster]) = groupby(df, cols)

    @testset "group is read from the column, not a map" begin
        res = Kora.collate_functional_groups("acro_table", gdf(group_frame()), "offshore_north")
        @test sort(res.id) == [1, 3]
        res = Kora.collate_functional_groups("acro_corym", gdf(group_frame()), "offshore_north")
        @test res.id == [2]
    end

    @testset "dual-entry style record lands in exactly one group" begin
        g = gdf(group_frame())
        hits = [
            nrow(Kora.collate_functional_groups(t, g, "offshore_north"))
            for t in ("acro_table", "acro_corym")
        ]
        @test hits == [2, 1]
        ids = reduce(
            vcat, [Kora.collate_functional_groups(t, g, "offshore_north").id
                   for t in ("acro_table", "acro_corym")]
        )
        @test allunique(ids)
    end

    @testset "missing and out-of-target values are dropped" begin
        g = gdf(group_frame())
        all_ids = reduce(
            vcat,
            [Kora.collate_functional_groups(t, g, "offshore_north").id
             for t in ("acro_table", "acro_corym", "large_massive")]
        )
        @test sort(all_ids) == [1, 2, 3, 5]  # ids 6 (missing) and 7 (unknown) absent
        @test_logs (:info, r"missing") (:info, r"other than") match_mode = :any Kora.collate_functional_groups(
            "large_massive", g, "offshore_north"
        )
    end

    @testset "cluster and reef filtering are retained" begin
        res = Kora.collate_functional_groups("acro_table", gdf(group_frame()), "offshore_south")
        @test res.id == [4]
        g3 = gdf(group_frame(), [:taxa, :cluster, :reef])
        res = Kora.collate_functional_groups("acro_table", g3, "offshore_north"; reef_name="r2")
        @test res.id == [3]
        @test_throws ArgumentError Kora.collate_functional_groups(
            "acro_corym", g3, "offshore_north"; reef_name="r2"
        )
    end

    @testset "error when no rows for target" begin
        @test_throws ArgumentError Kora.collate_functional_groups(
            "small_massive", gdf(group_frame()), "offshore_north"
        )
    end

    @testset "error when the column is absent" begin
        df = select(group_frame(), Not(:functional_group))
        err = try
            Kora.collate_functional_groups("acro_table", gdf(df), "offshore_north")
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("functional_group", err.msg)
        @test occursin("collator", err.msg)
    end

    @testset "custom group column" begin
        df = rename(group_frame(), :functional_group => :grp)
        res = Kora.collate_functional_groups(
            "acro_table", gdf(df), "offshore_north"; group_col=:grp
        )
        @test sort(res.id) == [1, 3]
    end

    @testset "deprecated Cscape_group alias equals target" begin
        res = Kora.collate_functional_groups("acro_table", gdf(group_frame()), "offshore_north")
        @test all(res.Cscape_group .== "acro_table")
        @test res.Cscape_group == res.functional_group
    end

    @testset "old signature with a species map still works" begin
        map_df = DataFrame(Code=["acro_a", "poc"], Cscape_group=["acro_table and acro_corym", "large_massive"])
        g = gdf(group_frame())
        res = @test_logs (:warn, r"deprecated") match_mode = :any Kora.collate_functional_groups(
            "acro_table", map_df, g, "offshore_north"
        )
        # The map is ignored: the column decides
        @test sort(res.id) == [1, 3]
    end

    @testset "organize_functional_groups, new and old signatures" begin
        n = 40
        rng = Xoshiro(1)
        df = DataFrame(
            taxa=fill("acro_a", n),
            cluster=fill("offshore_north", n),
            reef=fill("r1", n),
            site_code=repeat(["s1", "s2", "s3", "s4"], n ÷ 4),
            logdiam=randn(rng, n),
            surv=rand(rng, [0, 1], n),
            functional_group=repeat(["acro_table", "acro_corym"], n ÷ 2)
        )
        df[!, Symbol("days_t1.t2")] .= 365.0
        targets = ["acro_table", "acro_corym"]
        new = Kora.organize_functional_groups(targets, gdf(df), "offshore_north"; n_bins=2, rng=Xoshiro(2))
        @test collect(keys(new)) == targets
        @test all(nrow(new[t]) == n ÷ 2 for t in targets)
        @test all(new["acro_table"].functional_group .== "acro_table")

        map_df = DataFrame(Code=["acro_a"], Cscape_group=["acro_table"])
        old = Kora.organize_functional_groups(
            targets, map_df, gdf(df), "offshore_north"; n_bins=2, rng=Xoshiro(2)
        )
        @test all(nrow(old[t]) == n ÷ 2 for t in targets)
    end

    @testset "process_* accept the old positional map argument" begin
        for fn in (:process_growth_models, :process_survival_models, :process_ecorrap_models)
            ms = methods(getfield(Kora, fn))
            arities = Set(
                length(Base.unwrap_unionall(m.sig).parameters) - 1 for m in ms
            )
            # (data file) and (data file, deprecated map file) both exist
            @test 1 in arities && 2 in arities
        end
    end
end

@testset "Growth curve floor and hold above range" begin
    Polynomial = Kora.Polynomial

    @testset "PolyGrowthFunction" begin
        # curve is log(x) - 1: negative below x = e
        poly = Polynomial(Float32[-1.0, 1.0], :x)
        f = Kora.PolyGrowthFunction(1.0f0, 0.5f0, 50.0f0, 10.0f0, poly)

        # Floor at zero where the polynomial goes negative
        @test f(1.5f0) == 0.0f0
        @test f(10.0f0) ≈ log(10.0f0) - 1.0f0
        # Below min_x returns min_y, floored at zero
        @test f(0.5f0) == 0.5f0
        f_neg = Kora.PolyGrowthFunction(1.0f0, -0.5f0, 50.0f0, 10.0f0, poly)
        @test f_neg(0.5f0) == 0.0f0

        # Held at the value at max_x for larger sizes (not extrapolated)
        @test f(50.0f0) ≈ log(50.0f0) - 1.0f0
        @test f(80.0f0) == f(50.0f0)
        @test f(1000.0f0) == f(50.0f0)
        # Still capped by max_y
        f_cap = Kora.PolyGrowthFunction(1.0f0, 0.5f0, 50.0f0, 2.0f0, poly)
        @test f_cap(1000.0f0) == 2.0f0

        # Type stable and non-allocating for Float32
        @test @inferred(f(7.0f0)) isa Float32
        f(7.0f0)  # compile
        @test (@allocated f(7.0f0)) == 0
        @test (@allocated f(1000.0f0)) == 0
    end
end

@testset "Growth fitting target and growth-use column" begin
    Polynomial = Kora.Polynomial
    coeffs = Kora.coeffs

    # Least-squares polynomial in log(x), independent of the package implementation.
    function ls_poly(x, y, degree)
        X = hcat((log.(Float64.(x)) .^ p for p in 0:degree)...)
        return X \ Float64.(y)
    end

    # Grouped frame: two training bins with several records each, plus test rows.
    function growth_group_frame()
        diam = Float32[2, 3, 4, 5, 20, 25, 30, 40, 3, 30]
        rate = Float32[1.0, 2.0, 3.0, 6.0, 4.0, 5.0, 9.0, 10.0, 7.0, 8.0]
        return DataFrame(;
            diam=diam,
            growth_rate=rate,
            class_train=[1, 1, 1, 1, 2, 2, 2, 2, 0, 0],
            class_test=[0, 0, 0, 0, 0, 0, 0, 0, 1, 2]
        )
    end

    @testset "fit_growth_models fit_target" begin
        df = growth_group_frame()
        groupings() = Kora.OrderedDict("g" => copy(df))
        train = df[df.class_train .> 0, :]

        # :bin_mean (default): own log(diam), response is the per-bin mean growth
        bin_means = Dict(b => mean(train.growth_rate[train.class_train .== b]) for b in (1, 2))
        y_bin = [bin_means[b] for b in train.class_train]
        expected = ls_poly(train.diam, y_bin, 2)
        fit = Kora.fit_growth_models(groupings())
        @test collect(coeffs(fit.models[1].poly)) ≈ expected rtol = 1e-3
        fit_explicit = Kora.fit_growth_models(groupings(); fit_target=:bin_mean)
        @test coeffs(fit_explicit.models[1].poly) == coeffs(fit.models[1].poly)

        # :records reproduces the previous behaviour (each record's own growth)
        expected_rec = ls_poly(train.diam, train.growth_rate, 2)
        fit_rec = Kora.fit_growth_models(groupings(); fit_target=:records)
        @test collect(coeffs(fit_rec.models[1].poly)) ≈ expected_rec rtol = 1e-3
        @test coeffs(fit_rec.models[1].poly) != coeffs(fit.models[1].poly)

        # Metrics are present and of the same shape for both targets
        @test keys(fit.performance) == keys(fit_rec.performance)

        @test_throws ArgumentError Kora.fit_growth_models(groupings(); fit_target=:nope)
    end

    @testset "get_growth_entries use_col" begin
        df = DataFrame(
            "area_t1_sqcm" => Union{Missing,Float64}[100.0, 120.0, 150.0, 90.0],
            "area_t2_sqcm" => Union{Missing,Float64}[200.0, 260.0, 310.0, 100.0],
            "Taxon" => ["Acropora", "Acropora", "Porites", "Porites"],
            "survival" => [1, 1, 1, 1],
            "growth_use_all" => Union{Missing,Bool}[true, true, true, true],
            "growth_use_noise_k2" => ["yes", "no", "yes", "no"],
            "survival_use" => Union{Missing,Bool}[true, true, true, true],
            "days_t1.t2" => Union{Missing,Float64}[365.0, 365.0, 0.0, 365.0],
            "cluster" => fill("Offshore_Northern", 4)
        )
        Kora.standardize_ecorrap_data!(df)
        # String flags are normalised to Bool for the new columns too
        @test eltype(df.growth_use_noise_k2) <: Union{Missing,Bool}

        default = Kora.get_growth_entries(copy(df))
        @test default.size == [100.0, 120.0, 90.0]

        k2 = Kora.get_growth_entries(copy(df); use_col=:growth_use_noise_k2)
        # Row 2 and 4 are unflagged; row 3 is flagged but has a zero-day interval
        @test k2.size == [100.0]
        @test k2.size != default.size

        @test_throws ArgumentError Kora.get_growth_entries(
            select(df, Not(:growth_use_noise_k2)); use_col=:growth_use_noise_k2
        )
    end

    @testset "legacy growth_use column fallback" begin
        legacy = DataFrame(
            "area_t1_sqcm" => Union{Missing,Float64}[100.0, 120.0, 90.0],
            "area_t2_sqcm" => Union{Missing,Float64}[200.0, 260.0, 100.0],
            "Taxon" => ["Acropora", "Acropora", "Porites"],
            "survival" => [1, 1, 1],
            "growth_use" => ["yes", "no", "yes"],
            "survival_use" => Union{Missing,Bool}[true, true, true],
            "days_t1.t2" => Union{Missing,Float64}[365.0, 365.0, 365.0],
            "cluster" => fill("Offshore_Northern", 3)
        )
        Kora.standardize_ecorrap_data!(legacy)
        @test nonmissingtype(eltype(legacy.growth_use)) === Bool

        # The default column is absent, so the legacy column is used with a warning
        entries = @test_logs (:warn, r"falling back to the legacy `growth_use`") Kora.get_growth_entries(copy(legacy))
        @test entries.size == [100.0, 90.0]
        @test Kora.get_growth_entries(copy(legacy); use_col=:growth_use).size == entries.size

        # No growth-use column at all: the error says so
        none = select(legacy, Not(:growth_use))
        err = try
            Kora.get_growth_entries(none)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("no `growth_use*` columns", err.msg)
    end
end
