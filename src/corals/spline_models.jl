using LinearAlgebra: rank

"""
    NaturalCubicSpline

Regression spline in centred/scaled natural-log diameter. `knots` includes
the two boundary knots; `coefficients` follows the basis ordering in
`_natural_basis`. Scalar prediction evaluates that basis without temporary arrays.
Evaluation outside the boundaries uses the natural linear tails.
"""
struct NaturalCubicSpline
    log_center::Float32
    log_scale::Float32
    knots::Vector{Float32}
    coefficients::Vector{Float32}
end

function _natural_basis(z::T, knots::AbstractVector{T}) where {T<:AbstractFloat}
    values = T[one(T), z]
    length(knots) == 2 && return values
    upper = last(knots)
    reference = knots[end - 1]
    h(k) = (max(z - k, zero(T))^3 - max(z - upper, zero(T))^3) / (upper - k)
    for k in knots[1:(end - 2)]
        push!(values, h(k) - h(reference))
    end
    return values
end

function _natural_derivative(z::T, knots::AbstractVector{T}) where {T<:AbstractFloat}
    values = T[zero(T), one(T)]
    length(knots) == 2 && return values
    upper = last(knots)
    reference = knots[end - 1]
    h(k) = T(3) * (max(z - k, zero(T))^2 - max(z - upper, zero(T))^2) / (upper - k)
    for k in knots[1:(end - 2)]
        push!(values, h(k) - h(reference))
    end
    return values
end

function (s::NaturalCubicSpline)(x::Float32)::Float32
    z = (log(x) - s.log_center) / s.log_scale
    boundary = clamp(z, first(s.knots), last(s.knots))
    coefficients = s.coefficients
    prediction = coefficients[1] + boundary * coefficients[2]
    extrapolating = z != boundary
    derivative = 0.0f0 * coefficients[1] + coefficients[2]
    if length(s.knots) > 2
        upper = last(s.knots)
        reference = s.knots[end - 1]
        upper_distance = max(boundary - upper, 0.0f0)
        h(k) = (max(boundary - k, 0.0f0)^3 - upper_distance^3) / (upper - k)
        dh(k) = 3.0f0 * (max(boundary - k, 0.0f0)^2 - upper_distance^2) / (upper - k)
        reference_value = h(reference)
        reference_derivative = extrapolating ? dh(reference) : 0.0f0
        for i in 1:(length(s.knots) - 2)
            prediction += (h(s.knots[i]) - reference_value) * coefficients[i + 2]
            if extrapolating
                derivative += (dh(s.knots[i]) - reference_derivative) * coefficients[i + 2]
            end
        end
    end
    if extrapolating
        prediction += (z - boundary) * derivative
    end
    return prediction
end

function _fit_natural_spline(x::Vector{Float32}, y::Vector{Float32}; n_knots::Int=3)
    n_knots >= 0 || throw(ArgumentError("n_knots must be nonnegative"))
    length(x) == length(y) || throw(DimensionMismatch("Spline inputs differ in length"))
    all(isfinite, x) && all(>(0), x) ||
        throw(ArgumentError("Spline fitting requires finite positive diameters"))
    all(isfinite, y) || throw(ArgumentError("Spline responses must be finite"))
    length(unique(x)) >= 2 ||
        throw(ArgumentError("Spline fitting requires at least two distinct diameters"))
    log_x = log.(Float64.(x))
    center = minimum(log_x)
    scale = maximum(log_x) - center
    z = (log_x .- center) ./ scale
    interior = n_knots == 0 ? Float64[] :
        unique(quantile(z, collect(1:n_knots) ./ (n_knots + 1)))
    filter!(k -> 0 < k < 1, interior)
    while true
        knots = vcat(0.0, interior, 1.0)
        basis = reduce(vcat, permutedims.(_natural_basis.(z, Ref(knots))))
        if rank(basis) == size(basis, 2)
            coefficients = basis \ Float64.(y)
            spline = NaturalCubicSpline(
                Float32(center), Float32(scale), Float32.(knots), Float32.(coefficients)
            )
            if all(isfinite, spline.coefficients) && spline.log_scale > 0 &&
                    all(diff(spline.knots) .> 0) &&
                    rank(reduce(vcat, permutedims.(
                        _natural_basis.(Float32.(z), Ref(spline.knots))
                    ))) == length(coefficients)
                length(interior) == n_knots ||
                    @warn "Reduced spline interior knots" requested=n_knots effective=length(interior)
                return spline
            end
        end
        isempty(interior) &&
            throw(ArgumentError("Spline basis is rank deficient even without interior knots"))
        deleteat!(interior, cld(length(interior), 2))
    end
end

struct SplineGrowthFunction <: Function
    min_x::Float32
    min_y::Float32
    max_x::Float32
    max_y::Float32
    spline::NaturalCubicSpline
end

struct SplineSurvivalFunction <: Function
    min_x::Float32
    min_y::Float32
    max_x::Float32
    max_y::Float32
    spline::NaturalCubicSpline
end

function _spline_diameter(x::AbstractFloat)::Float32
    isfinite(x) && x >= 0 ||
        throw(ArgumentError("Spline prediction requires a finite nonnegative diameter"))
    d = Float32(x)
    isfinite(d) || throw(ArgumentError("Diameter cannot be represented as Float32"))
    return d
end

"""
Spline growth retains the observed lower-size response and training maximum
growth cap, with natural linear upper tails. Shrinkage is limited to the current
diameter to prevent negative colony sizes; zero diameter has zero growth.
"""
function (f::SplineGrowthFunction)(x::AbstractFloat)::Float32
    d = _spline_diameter(x)
    d == 0 && return 0.0f0
    prediction = d < f.min_x ? f.min_y : min(f.spline(d), f.max_y)
    return max(prediction, -d)
end

function (f::SplineSurvivalFunction)(x::AbstractFloat)::Float32
    d = _spline_diameter(x)
    d == 0 && return 0.0f0
    return clamp(f.spline(d), 0.0f0, 1.0f0)
end

struct SplineGrowthModel <: AbstractCoralBehavior
    names::Vector{String}
    models::Vector{SplineGrowthFunction}
    performance::NamedTuple
end

struct SplineSurvivalModel <: AbstractCoralBehavior
    names::Vector{String}
    models::Vector{SplineSurvivalFunction}
    performance::NamedTuple
end

const GrowthModelCollection = Union{PolyGrowthModel,SplineGrowthModel}
const SurvivalModelCollection = Union{PolySurvivalModel,SplineSurvivalModel}
const SplineModelCollection = Union{SplineGrowthModel,SplineSurvivalModel}

Base.length(m::SplineModelCollection) = length(m.models)
Base.getindex(m::SplineModelCollection, i::Int) = m.models[i]

model_description(f::Union{PolyGrowthFunction,PolySurvivalFunction}) = string(f.poly)
model_description(f::Union{SplineGrowthFunction,SplineSurvivalFunction}) =
    "Natural cubic spline ($(length(f.spline.knots) - 2) interior knots)"

function Base.show(io::IO, ::MIME"text/plain", m::SplineModelCollection)
    println(io, nameof(typeof(m)))
    pretty_table(io, hcat(m.names, model_description.(m.models));
        column_labels=["Group", "Model"])
    for split in (:train, :test)
        println(io, split)
        metrics = getfield(m.performance, split)
        pretty_table(io, hcat(m.names, (getfield(metrics, k) for k in keys(metrics))...);
            column_labels=["Group", string.(keys(metrics))...])
    end
end
