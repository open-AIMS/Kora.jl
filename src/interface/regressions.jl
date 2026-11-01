using Polynomials: Polynomial, coeffs

"""
    fit_growth_models(
        groupings::OrderedDict{String, DataFrame}; degree=2
    )::PolyGrowthModel

Fit polynomial growth models to grouped coral data.

# Arguments
- `groupings` : An `OrderedDict` mapping functional-group names to `DataFrame`s,
  each containing `diam` (coral diameter in cm) and `growth_rate` columns, with a
  train/test split column produced by `get_growth_entries`.
- `degree` : Degree of the polynomial fitted to `log(diam)` vs `growth_rate`
  (default: 2).
- `training_limits` : Use training rows only for maximum diameter/growth limits
  (default: `false`, retaining the legacy whole-group limits). Set to `true`
  for held-out model comparisons.

# Returns
A `PolyGrowthModel` containing one fitted function per
functional group and train/test performance metrics for all [`ALL_METRICS`](@ref).

# See Also
[`fit_survival_models`](@ref), [`save_models`](@ref)
"""
function fit_growth_models(
    groupings::OrderedDict{String,DataFrame}; degree::Int=2, training_limits::Bool=false
)::PolyGrowthModel
    models = PolyGrowthFunction{Float32,Polynomial{Float32,:x}}[]

    g = length(values(groupings))
    m = length(ALL_METRICS)

    train_ = NamedTuple((
        Symbol(k) => Vector{Float32}(undef, g) for k in Kora.ALL_METRICS
    ))
    test_ = deepcopy(train_)

    for (i, (_, df)) in enumerate(groupings)
        isempty(df) && continue

        sub_df = df[df[!, TRAIN_CLASS] .> 0, :]

        x_idx = sortperm(sub_df.diam)
        xi = Float32.(sub_df.diam[x_idx])
        yi = Float32.(sub_df.growth_rate[x_idx])

        # Fit model (coefficients coerced to Float32 to keep the model concrete)
        m = Polynomial(Float32.(coeffs(curve_fit(Polynomial, log.(xi), yi, degree))), :x)

        # Create growth function, passing in the maximum observed size and growth
        limits_df = training_limits ? sub_df : df
        model = PolyGrowthFunction(xi, yi, m, maximum(limits_df.diam), maximum(limits_df.growth_rate))
        prediction = model.(xi)
        push!(models, model)

        # Collate training metrics
        for m in ALL_METRICS
            getfield(train_, Symbol(m))[i] = m(xi .+ prediction, xi .+ yi)
        end

        # As above, but for test data
        sub_df = df[df[!, TEST_CLASS] .> 0, :]
        x_idx = sortperm(sub_df.diam)
        xi = Float32.(sub_df.diam[x_idx])
        yi = Float32.(sub_df.growth_rate[x_idx])

        prediction = model.(xi)

        # Collate training metrics
        for m in ALL_METRICS
            getfield(test_, Symbol(m))[i] = m(xi .+ prediction, xi .+ yi)
        end
    end

    return PolyGrowthModel(
        collect(keys(groupings)),
        models,
        (;
            train=train_,
            test=test_
        )
    )
end

"""
    fit_survival_models(
        groupings::OrderedDict{String, DataFrame}; degree=2
    )

Fit polynomial survival models to grouped coral data using least squares.

The response is the annualized survival probability estimated for each training
size bin. Predictions are clamped to `[0, 1]`; no logistic or complementary
log-log link is applied.

The polynomial is fitted against `log(diam)`, the colony size at the start of the
observation interval. This matches how the size classes are built
(`train_test_split!`) and how the model is used in simulation, where survival is
applied to the current size before growth. `diam_next` (size at the next survey) is
not used, as it includes growth for surviving colonies.

# Returns
A `PolySurvivalModel` containing one fitted function per functional group and
train/test performance metrics for all [`ALL_METRICS`](@ref).
"""
function fit_survival_models(
    groupings::OrderedDict{String,DataFrame}; degree::Int64=2
)::PolySurvivalModel
    models = PolySurvivalFunction{Float32,Polynomial{Float32,:x}}[]
    g = length(values(groupings))
    m = length(ALL_METRICS)

    train_ = NamedTuple((
        Symbol(k) => Vector{Float32}(undef, g) for k in Kora.ALL_METRICS
    ))
    test_ = deepcopy(train_)

    for (i, (_, df)) in enumerate(groupings)
        isempty(df) && continue

        sub_df = df[df[!, TRAIN_CLASS] .> 0, :]

        # Fit against size at the START of the interval (`diam`): the size classes are built
        # on `diam`, and the simulation applies survival before growth, at the current size.
        x_idx = sortperm(sub_df.diam)
        xi = Float32.(sub_df.diam[x_idx])
        yi = Float32.(sub_df[x_idx, TRAIN_CLASS_MEAN_ID])

        # Fit model (coefficients coerced to Float32 to keep the model concrete)
        m = Polynomial(Float32.(coeffs(curve_fit(Polynomial, log.(xi), yi, degree))), :x)

        # Create survival function
        model = PolySurvivalFunction(xi, yi, m)

        # Calculate metrics
        prediction = model.(xi)
        push!(models, model)

        # Collate training metrics
        for m in ALL_METRICS
            getfield(train_, Symbol(m))[i] = m(prediction, yi)
        end

        # Repeat above for test data
        sub_df = df[df.class_test .> 0, :]
        x_idx = sortperm(sub_df.diam)
        xi = sub_df.diam[x_idx]
        yi = sub_df.class_test_mean[x_idx]
        prediction = model.(xi)

        # Collate training metrics
        for m in ALL_METRICS
            getfield(test_, Symbol(m))[i] = m(prediction, yi)
        end
    end

    return PolySurvivalModel(
        collect(keys(groupings)),
        models,
        (;
            train=train_,
            test=test_
        )
    )
end
