"""
    fit_growth_spline_models(groupings; n_knots=3)

Fit natural cubic regression splines to annualized growth against log-diameter.
Knots and growth limits use training rows only. Duplicate or rank-deficient
interior knots are reduced explicitly, down to a linear spline if necessary.
Performance retains the polynomial API's next-year-diameter metric convention.
"""
function fit_growth_spline_models(
    groupings::OrderedDict{String,DataFrame}; n_knots::Int=3
)::SplineGrowthModel
    return _fit_spline_models(groupings, :growth; n_knots)
end

"""
    fit_survival_spline_models(groupings; n_knots=3)

Fit natural cubic regression splines to the existing annualized training
size-bin survival estimates against log-diameter. Each row retains its bin's
response, preserving bin-count weighting. Predictions are clamped to [0, 1].
"""
function fit_survival_spline_models(
    groupings::OrderedDict{String,DataFrame}; n_knots::Int=3
)::SplineSurvivalModel
    return _fit_spline_models(groupings, :survival; n_knots)
end

function _fit_spline_models(groupings, kind::Symbol; n_knots::Int)
    isempty(groupings) && throw(ArgumentError("No functional groups supplied"))
    train_metrics = (; (Symbol(m) => Float32[] for m in ALL_METRICS)...)
    test_metrics = deepcopy(train_metrics)
    models = kind == :growth ? SplineGrowthFunction[] : SplineSurvivalFunction[]
    for (name, df) in groupings
        train = df[df[!, TRAIN_CLASS] .> 0, :]
        test = df[df[!, TEST_CLASS] .> 0, :]
        isempty(train) && throw(ArgumentError("No training observations for $name"))
        isempty(test) && throw(ArgumentError("No test observations for $name"))
        sort!(train, :diam)
        x = Float32.(train.diam)
        y = Float32.(kind == :growth ? train.growth_rate : train[!, TRAIN_CLASS_MEAN_ID])
        spline = _fit_natural_spline(x, y; n_knots)
        model = kind == :growth ?
            SplineGrowthFunction(first(x), first(y), last(x), maximum(y), spline) :
            SplineSurvivalFunction(first(x), first(y), last(x), last(y), spline)
        push!(models, model)
        for (data, class_mean, metrics) in (
            (train, TRAIN_CLASS_MEAN_ID, train_metrics),
            (test, TEST_CLASS_MEAN_ID, test_metrics)
        )
            xi = Float32.(data.diam)
            all(isfinite, xi) && all(>(0), xi) ||
                throw(ArgumentError("Invalid evaluation diameters for $name"))
            yi = Float32.(kind == :growth ? data.growth_rate : data[!, class_mean])
            all(isfinite, yi) || throw(ArgumentError("Invalid evaluation responses for $name"))
            prediction = model.(xi)
            kind == :growth && (prediction = xi .+ prediction; yi = xi .+ yi)
            for metric in ALL_METRICS
                push!(getfield(metrics, Symbol(metric)), Float32(metric(prediction, yi)))
            end
        end
    end
    performance = (train=train_metrics, test=test_metrics)
    return kind == :growth ?
        SplineGrowthModel(collect(keys(groupings)), models, performance) :
        SplineSurvivalModel(collect(keys(groupings)), models, performance)
end
