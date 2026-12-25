using Polynomials: Polynomial, coeffs

"""
    fit_growth_models(
        groupings::OrderedDict{String, DataFrame};
        degree=2, fit_target=:bin_mean
    )::PolyGrowthModel

Fit polynomial growth models to grouped coral data.

# Arguments
- `groupings` : An `OrderedDict` mapping functional-group names to `DataFrame`s,
  each containing `diam` (coral diameter in cm) and `growth_rate` columns, with a
  train/test split column produced by `get_growth_entries`.
- `degree` : Degree of the polynomial fitted to `log(diam)` vs growth
  (default: 2).
- `fit_target` : What the polynomial is regressed on.
  - `:bin_mean` (default) : the "survival-style bin fit". Each training record is
    placed at its own `log(diam)` and its response is the mean `growth_rate` (cm/yr
    diameter increment) of the training records in the same size bin (the bins
    given by the `class_train` column, shared with survival fitting; no new bins
    are created). This matches how [`fit_survival_models`](@ref) regresses on
    per-bin means.
  - `:records` : the polynomial is regressed on each training record's own
    `growth_rate`.
  Any other value throws an `ArgumentError`.

Train and test performance metrics are always evaluated against each record's own
`growth_rate`, whatever `fit_target` is, so metrics are comparable between targets.

# Returns
A `PolyGrowthModel` containing one fitted function per
functional group and train/test performance metrics for all [`ALL_METRICS`](@ref).
See `PolyGrowthFunction` for how the fitted curve is evaluated (floored at
zero, held constant above the largest observed size).

# See Also
[`fit_survival_models`](@ref), [`save_models`](@ref)
"""
function fit_growth_models(
    groupings::OrderedDict{String,DataFrame};
    degree::Int=2,
    fit_target::Symbol=:bin_mean
)::PolyGrowthModel
    if fit_target !== :bin_mean && fit_target !== :records
        throw(ArgumentError(
            "`fit_target` must be :bin_mean or :records, got :$(fit_target)"
        ))
    end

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

        # Regression response: either each record's own growth or the mean growth of
        # the training records in the same size bin.
        y_fit = if fit_target === :records
            yi
        else
            bins = sub_df[x_idx, TRAIN_CLASS]
            bin_sum = Dict{eltype(bins),Float64}()
            bin_n = Dict{eltype(bins),Int}()
            for (b, y) in zip(bins, yi)
                bin_sum[b] = get(bin_sum, b, 0.0) + y
                bin_n[b] = get(bin_n, b, 0) + 1
            end
            Float32[bin_sum[b] / bin_n[b] for b in bins]
        end

        # Fit model (coefficients coerced to Float32 to keep the model concrete)
        m = Polynomial(Float32.(coeffs(curve_fit(Polynomial, log.(xi), y_fit, degree))), :x)

        # Create growth function, passing in the maximum observed size and growth
        model = PolyGrowthFunction(xi, y_fit, m, maximum(df.diam), maximum(df.growth_rate))
        prediction = model.(xi)
        push!(models, model)

        # Collate training metrics (against each record's own growth)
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
