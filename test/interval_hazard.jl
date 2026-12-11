using Test, Kora, Random, Statistics, LinearAlgebra

@testset "Interval cloglog derivatives" begin
    for eta in (-15.0, -3.0, 0.0, 2.0), died in (false, true)
        step = 1e-4
        value, gradient, hessian = cloglog_terms(eta, died)
        tree_gradient, tree_hessian = Kora.EvoTrees.gradreg_grad_hess(Kora.IntervalCloglogLoss, eta, Int(died))
        @test tree_gradient == gradient
        @test tree_hessian == hessian
        plus, minus = cloglog_terms(eta + step, died)[1], cloglog_terms(eta - step, died)[1]
        @test gradient ≈ (plus - minus) / (2step) rtol=1e-5 atol=1e-7
        @test hessian ≈ (plus - 2value + minus) / step^2 rtol=1e-3 atol=1e-6
        @test hessian >= 0
    end
    @test_throws ArgumentError cloglog_terms(NaN, false)
end

@testset "GP algebra, exact tree loss and simulation dispatch" begin
    knots = [-2.0, -0.5, 0.0, 1.0, 2.0]
    curvature, roughness = Kora._iw_curvature(knots)
    @test roughness * ones(5) ≈ zeros(3) atol=1e-14
    @test roughness * knots ≈ zeros(3) atol=1e-14
    z = [-3.0, -1.0, 0.5, 3.0]
    @test Kora._iw_design(knots, curvature, z) * ones(5) ≈ ones(4)
    @test Kora._iw_design(knots, curvature, z) * knots ≈ z
    rng = Xoshiro(921)
    x = exp.(rand(rng, 600) .* 3 .+ 1)
    years = rand(rng, 600) .* 1.5 .+ 0.25
    survival = rand(rng, 600) .< exp.(-0.25 .* years)
    zero_spline = Kora.NaturalCubicSpline(0.0f0, 1.0f0, [0.0f0, 1.0f0], [0.0f0, 0.0f0])
    zero_growth = Kora.SplineGrowthFunction(1.0f0, 0.0f0, 100.0f0, 0.0f0, zero_spline)
    growth_fixture = Kora.SplineGrowthModel(Kora.TARGET_GROUPS, fill(zero_growth, 5),
        (train=(;), test=(;)))
    for model in (fit_gp_hazard(x, survival, years; lambda=100.0),
        fit_evotree_hazard(x, survival, years; nrounds=20, max_depth=2))
        p = predict_hazard(model, x, years)
        @test all(0 .<= p.interval .<= 1)
        @test p.interval ≈ p.annual .^ years
        @test model(10.0f0) ≈ only(predict_hazard(model, [10.0]).annual)
        @test model(0.0f0) == 0
        @test_throws ArgumentError model(-1.0f0)
        @test_throws ArgumentError predict_hazard(model, [10.0], [0.0])
        @test predict_hazard(model, [maximum(x) * 2]).outside_training_support == [true]
        collection = IntervalSurvivalModel(Kora.TARGET_GROUPS, fill(model, 5))
        reef = initialize_reef(; n_timesteps=2, n_locs=1, survival_models=collection,
            growth_models=growth_fixture)
        @test reef.survival_models[1](10.0f0) == model(10.0f0)
    end
    @test_throws HazardFitFailure fit_gp_hazard(x, ones(600), years)
    @test_throws ArgumentError fit_evotree_hazard(x, survival, years; nrounds=0)
    tree1 = fit_evotree_hazard(fill(10.0, 600), survival, years; nrounds=1)
    intercept = Kora._constant_hazard(.!survival, log.(years))
    @test only(predict_hazard(tree1, [10.0]).log_hazard) ≈ intercept atol=1e-5
    @test abs(sum(cloglog_terms(intercept + log(t), !s)[2] for (t, s) in zip(years, survival))) < 1e-7
end

@testset "Allocation-free batched survival kernels agree with the reference" begin
    rng = Xoshiro(20261110)
    x = exp.(rand(rng, 600) .* 3 .+ 1)
    years = rand(rng, 600) .* 1.5 .+ 0.25
    survival = rand(rng, 600) .< exp.(-0.25 .* years)
    gp = fit_gp_hazard(x, survival, years; lambda=100.0)
    tree = fit_evotree_hazard(x, survival, years; nrounds=20, max_depth=2)
    diameters = Float32.(exp.(rand(rng, 4000) .* (log(300.0) - log(0.4)) .+ log(0.4)))   # incl. outside training support
    diameters[1:25:end] .= 0.0f0                                                        # zeros stay dead
    for model in (gp, tree)
        # scalar kernel: reference predict_hazard (GP differs only by summation order, ~1e-15; tree path is the reference itself)
        for d in diameters[diameters .> 0][1:300]
            @test Kora.annual_survival_f64(model, Float64(d)) ≈ only(predict_hazard(model, [Float64(d)]).annual) rtol=1e-12
        end
        probabilities = Vector{Float32}(undef, length(diameters))
        annual_survival!(probabilities, model, diameters)
        reference = Float32[model(d) for d in diameters]
        @test maximum(abs.(probabilities .- reference)) <= 2f-7
        @test all(probabilities[diameters .== 0] .== 0)
        # survival!: same random stream and decisions as the generic per-colony loop (draw first, then model call)
        a = copy(diameters); b = copy(diameters)
        Kora.survival!(model, a, Xoshiro(77))
        r = Xoshiro(77)
        for i in eachindex(b)
            b[i] *= rand(r, Float32) < model(b[i])
        end
        @test a == b
        @test_throws ArgumentError Kora.annual_survival_f64(model, -1.0)
        @test_throws ArgumentError Kora.annual_survival_f64(model, NaN)
        @test_throws ArgumentError annual_survival!(Vector{Float32}(undef, 1), model, Float32[-1])
        @test_throws DimensionMismatch annual_survival!(Vector{Float32}(undef, 2), model, Float32[1])
        @test outside_training_support(model, maximum(x) * 2)
        @test !outside_training_support(model, median(x))
    end
    # The GP kernel itself performs no allocation (after compilation).
    Kora.annual_survival_f64(gp, 10.0)
    @test (@allocated Kora.annual_survival_f64(gp, 10.0)) == 0
    # Type stability: concrete inferred return types (a prerequisite for juliac --trim=safe)
    @test Base.return_types(Kora.annual_survival_f64, (typeof(gp), Float64)) == [Float64]
    @test Base.return_types(annual_survival!, (Vector{Float32}, typeof(gp), Vector{Float32})) == [Nothing]
end
