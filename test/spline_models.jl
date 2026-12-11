using Test, Kora, DataFrames, Random
using LinearAlgebra

function spline_test_group()
    x = Float32.(exp.(range(0, 4; length=200)))
    DataFrame(;
        diam=x, growth_rate=Float32.(1 .+ sin.(log.(x))),
        class_train=Int.(isodd.(1:200)), class_test=Int.(iseven.(1:200)),
        class_train_mean=Float32.(0.6 .+ 0.1 .* sin.(log.(x))),
        class_test_mean=Float32.(0.6 .+ 0.1 .* sin.(log.(x)))
    )
end

function allocating_spline_reference(s::NaturalCubicSpline, x::Float32)
    z = (log(x) - s.log_center) / s.log_scale
    boundary = clamp(z, first(s.knots), last(s.knots))
    prediction = sum(Kora._natural_basis(boundary, s.knots) .* s.coefficients)
    if z != boundary
        prediction += (z - boundary) *
            sum(Kora._natural_derivative(boundary, s.knots) .* s.coefficients)
    end
    return prediction
end

function spline_prediction_allocations(model, diameters)
    total = 0.0f0
    bytes = @allocated for x in diameters
        total += model(x)
    end
    return bytes, total
end

@testset "Natural cubic splines" begin
    df = spline_test_group()
    groupings = Kora.OrderedDict("g" => df)
    growth = fit_growth_spline_models(groupings)
    survival = fit_survival_spline_models(groupings)
    @test length(growth) == length(survival) == 1
    @test length(growth[1].spline.knots) == 5
    @test growth[1].max_x == maximum(df.diam[df.class_train .> 0])
    @test growth[1].max_y == maximum(df.growth_rate[df.class_train .> 0])
    @test all(isfinite, growth[1].(df.diam))
    @test all(p -> 0 <= p <= 1, survival[1].(df.diam))
    @test survival[1](10.0) isa Float32
    @test growth[1](0.0f0) == survival[1](0.0f0) == 0
    @test_throws ArgumentError growth[1](-1.0f0)
    @test_throws ArgumentError survival[1](NaN32)
    @test_throws ArgumentError fit_growth_spline_models(Kora.OrderedDict("g" => df[1:0, :]))
    @test_throws ArgumentError Kora._fit_natural_spline(fill(1.0f0, 10), ones(Float32, 10))
    linear = Kora._fit_natural_spline(Float32[1, 1, 10, 10], Float32[2, 2, 3, 3])
    @test length(linear.knots) == 2
    @test linear(10.0f0) ≈ 3.0f0
    for k in growth[1].spline.knots
        h = 1.0e-5
        knots = Float64.(growth[1].spline.knots)
        c = Float64.(growth[1].spline.coefficients)
        value(z) = dot(Kora._natural_basis(z, knots), c)
        @test value(Float64(k) - h) ≈ value(Float64(k) + h) atol=1e-3
        @test dot(Kora._natural_derivative(Float64(k) - h, knots), c) ≈
            dot(Kora._natural_derivative(Float64(k) + h, knots), c) atol=1e-3
    end
    s = growth[1].spline
    tail(z) = s(Float32(exp(s.log_center + z * s.log_scale)))
    @test tail(2) - tail(1.5) ≈ tail(1.5) - tail(1) atol=1e-4
    shrinking = Kora._fit_natural_spline(Float32[1, 10], Float32[-100, -100]; n_knots=0)
    constrained = SplineGrowthFunction(1, -100, 10, -100, shrinking)
    @test constrained(2.0f0) == -2.0f0
    @test constrained(10000.0f0) >= -10000.0f0
    @test occursin("SplineGrowthModel", sprint(show, MIME"text/plain"(), growth))

    @testset "Allocation-free prediction equivalence" begin
        rng = Xoshiro(5801)
        for n_knots in 0:3
            spline = Kora._fit_natural_spline(df.diam, df.growth_rate; n_knots)
            diameters = vcat(
                Float32[0.01, 0.1, 1, 10, 100, 10000],
                exp.(spline.log_center .+ spline.log_scale .* spline.knots),
                exp.(rand(rng, Float32, 500) .* 12.0f0 .- 4.0f0)
            )
            # Keep the original Float32 accumulation order, including both tails.
            @test spline.(diameters) == allocating_spline_reference.(Ref(spline), diameters)
            for model in (
                spline,
                SplineGrowthFunction(1, 1, 50, 3, spline),
                SplineSurvivalFunction(1, 0.5, 50, 1, spline)
            )
                spline_prediction_allocations(model, diameters)
                bytes, total = spline_prediction_allocations(model, diameters)
                @test bytes == 0
                @test isfinite(total)
            end
        end
    end

    @testset "JSON round trips and validation" begin
        mktempdir() do dir
            for m in (growth, survival)
                file = joinpath(dir, "spline.json")
                save_models(m, file)
                loaded = load_spline_models(file)
                @test typeof(loaded) == typeof(m)
                @test loaded.names == m.names
                @test loaded[1].spline.knots == m[1].spline.knots
                @test loaded[1].(df.diam) == m[1].(df.diam)
                @test_throws ErrorException load_models(file)
                doc = Kora.JSON.parse(read(file, String))
                doc["models"][1]["type"] = "Unknown"
                @test_throws ArgumentError load_spline_models_from_string(Kora.JSON.json(doc))
            end
            file = joinpath(dir, "old.json")
            poly = Kora.fit_growth_models(groupings; degree=2)
            save_models(poly, file)
            @test load_models(file)[1].(df.diam) == poly[1].(df.diam)
        end
    end
    @testset "Native simulation combinations" begin
        all_groups = Kora.OrderedDict(name => copy(df) for name in Kora.TARGET_GROUPS)
        spline_growth = fit_growth_spline_models(all_groups)
        spline_survival = fit_survival_spline_models(all_groups)
        poly_growth = Kora.fit_growth_models(all_groups)
        poly_survival = Kora.fit_survival_models(all_groups)
        for gm in (poly_growth, spline_growth), sm in (poly_survival, spline_survival)
            env = Kora.generate_example_environment(3, 1; rng=Xoshiro(17))
            rs = Kora.initialize_reef(; n_timesteps=3, n_locs=1,
                growth_models=gm, survival_models=sm)
            Kora.initialize_coral_population!(rs; rng=Xoshiro(17))
            Kora.run_model!(rs, env; rng=Xoshiro(17))
            @test all(isfinite, Kora.coral_cover(rs))
        end
    end
    @testset "Per-group recruitment fractions" begin
        env = Kora.generate_example_environment(6, 1; rng=Xoshiro(3))
        groups = Kora.OrderedDict(name => copy(df) for name in Kora.TARGET_GROUPS)
        growth, survival = Kora.fit_growth_models(groups), Kora.fit_survival_models(groups)
        run(recruits) = begin
            rs = Kora.initialize_reef(; n_timesteps=6, n_locs=1,
                growth_models=growth, survival_models=survival)
            Kora.initialize_coral_population!(rs; rng=Xoshiro(3))
            Kora.run_model!(rs, env; recruits=recruits, self_seed=1.0f0, rng=Xoshiro(3))
            Kora.coral_cover(rs)
        end
        n = length(Kora.TARGET_GROUPS)
        @test run(0.06f0) == run(fill(0.06f0, n))            # uniform vector == scalar
        @test run(0.06f0) != run(vcat(0.0f0, fill(0.06f0, n - 1)))  # group 1 switched off changes the run
        @test_throws DimensionMismatch run(fill(0.06f0, n - 1))
    end
    @testset "New data growth flag" begin
        raw = DataFrame(; cluster=fill("offshore_northern", 2), growth_use_all=[true, true],
            growth_use_no_neg=[true, false], survival_use=[true, true])
        Kora.standardize_ecorrap_data!(raw)
        @test raw.growth_use == [true, false]
        raw.growth_use .= false
        Kora.standardize_ecorrap_data!(raw)
        @test raw.growth_use == [false, false]
    end
end
