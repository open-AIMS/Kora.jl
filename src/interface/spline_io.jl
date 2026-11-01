function _model_to_entry(
    f::Union{SplineGrowthFunction,SplineSurvivalFunction}, name::String
)::Dict{String,Any}
    return Dict{String,Any}(
        "type" => string(nameof(typeof(f))), "name" => name, "dtype" => "float32",
        "min_x" => f.min_x, "min_y" => f.min_y, "max_x" => f.max_x, "max_y" => f.max_y,
        "basis" => "natural_cubic_truncated_power_v1", "predictor" => "log_diameter",
        "log_center" => f.spline.log_center, "log_scale" => f.spline.log_scale,
        "knots" => f.spline.knots, "coefficients" => f.spline.coefficients,
        "extrapolation" => "linear",
        "constraints" => f isa SplineGrowthFunction ?
            "observed_lower_growth_training_max_cap_nonnegative_diameter" :
            "probability_clamp_zero_at_zero_diameter"
    )
end

"""
    save_models(m::Union{SplineGrowthModel,SplineSurvivalModel}, filepath; region="")

Write a self-contained version-2 spline specification. Use `load_spline_models`
to reload it; the existing polynomial/AOT loader remains version-1-only.
"""
function save_models(m::SplineModelCollection, filepath::String; region::String="")::Nothing
    length(m.names) == length(m.models) ||
        throw(DimensionMismatch("Model names and functions differ in length"))
    doc = Dict{String,Any}(
        "format_version" => 2, "model_kind" => m isa SplineGrowthModel ? "growth" : "survival",
        "region" => region, "fitted_at" => format(now(), "yyyy-mm-ddTHH:MM:SS"),
        "models" => [_model_to_entry(m.models[i], m.names[i]) for i in eachindex(m.names)],
        "performance" => _performance_to_dict(m.performance)
    )
    open(filepath, "w") do io
        JSON.print(io, doc, 2)
    end
    return nothing
end

function _spline_number(x, field)::Float32
    x isa Real && !(x isa Bool) ||
        throw(ArgumentError("$field must be numeric"))
    v = Float32(x)
    isfinite(v) || throw(ArgumentError("$field must be finite Float32"))
    return v
end

function load_spline_models_from_string(content::String)::SplineModelCollection
    doc = JSON.parse(content)
    doc isa AbstractDict || throw(ArgumentError("Spline specification must be an object"))
    validate_spec(doc, ["format_version", "model_kind", "models", "performance"], "spline")
    doc["format_version"] == 2 || throw(ArgumentError("Spline specification requires format_version 2"))
    kind = doc["model_kind"]
    kind in ("growth", "survival") || throw(ArgumentError("Unknown spline model_kind $kind"))
    expected_type = kind == "growth" ? "SplineGrowthFunction" : "SplineSurvivalFunction"
    expected_constraints = kind == "growth" ?
        "observed_lower_growth_training_max_cap_nonnegative_diameter" :
        "probability_clamp_zero_at_zero_diameter"
    models = kind == "growth" ? SplineGrowthFunction[] : SplineSurvivalFunction[]
    names = String[]
    entries = doc["models"]
    entries isa AbstractVector && !isempty(entries) ||
        throw(ArgumentError("Spline models must be a nonempty array"))
    for entry in entries
        entry isa AbstractDict || throw(ArgumentError("Spline model entry must be an object"))
        validate_spec(entry, [
            "type", "name", "dtype", "min_x", "min_y", "max_x", "max_y", "basis",
            "predictor", "log_center", "log_scale", "knots", "coefficients",
            "extrapolation", "constraints"
        ], "spline model")
        entry["type"] == expected_type || throw(ArgumentError("Unexpected spline type $(entry["type"])"))
        entry["dtype"] == "float32" || throw(ArgumentError("Spline dtype must be float32"))
        entry["basis"] == "natural_cubic_truncated_power_v1" ||
            throw(ArgumentError("Unsupported spline basis"))
        entry["predictor"] == "log_diameter" || throw(ArgumentError("Unsupported spline predictor"))
        entry["extrapolation"] == "linear" || throw(ArgumentError("Unsupported spline extrapolation"))
        entry["constraints"] == expected_constraints || throw(ArgumentError("Unsupported spline constraints"))
        name = entry["name"]
        name isa String && !isempty(name) && name ∉ names ||
            throw(ArgumentError("Spline model names must be nonempty and unique"))
        entry["knots"] isa AbstractVector && entry["coefficients"] isa AbstractVector ||
            throw(ArgumentError("Spline knots and coefficients must be arrays"))
        knots = [_spline_number(v, "knots") for v in entry["knots"]]
        coefficients = [_spline_number(v, "coefficients") for v in entry["coefficients"]]
        length(knots) >= 2 && all(diff(knots) .> 0) &&
            first(knots) == 0 && last(knots) == 1 ||
            throw(ArgumentError("Spline knots must increase strictly from 0 to 1"))
        length(coefficients) == length(knots) ||
            throw(ArgumentError("Spline coefficient count must match knot count"))
        center = _spline_number(entry["log_center"], "log_center")
        scale = _spline_number(entry["log_scale"], "log_scale")
        scale > 0 || throw(ArgumentError("Spline log_scale must be positive"))
        limits = [_spline_number(entry[k], k) for k in ("min_x", "min_y", "max_x", "max_y")]
        limits[3] > limits[1] > 0 || throw(ArgumentError("Invalid spline diameter limits"))
        isapprox(log(limits[1]), center; atol=1f-5) &&
            isapprox(log(limits[3]), center + scale; atol=1f-5) ||
            throw(ArgumentError("Spline transform and diameter limits disagree"))
        spline = NaturalCubicSpline(center, scale, knots, coefficients)
        model = kind == "growth" ? SplineGrowthFunction(limits..., spline) :
            SplineSurvivalFunction(limits..., spline)
        push!(names, name)
        push!(models, model)
    end
    perf = doc["performance"]
    perf isa AbstractDict || throw(ArgumentError("Performance must be an object"))
    metrics = map(("train", "test")) do split
        haskey(perf, split) && perf[split] isa AbstractDict ||
            throw(ArgumentError("Missing performance $split"))
        (; (Symbol(k) => begin
            haskey(perf[split], k) || throw(ArgumentError("Missing metric $k"))
            values = perf[split][k]
            values isa AbstractVector && length(values) == length(names) ||
                throw(ArgumentError("Wrong metric length for $split/$k"))
            [isnothing(v) ? NaN32 : _spline_number(v, "$split/$k") for v in values]
        end for k in _METRIC_NAMES)...)
    end
    performance = (train=metrics[1], test=metrics[2])
    return kind == "growth" ? SplineGrowthModel(names, models, performance) :
        SplineSurvivalModel(names, models, performance)
end

"""Load a version-2 spline specification without changing the polynomial/AOT loader."""
load_spline_models(filepath::String) = load_spline_models_from_string(read(filepath, String))
