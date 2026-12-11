using LinearAlgebra
import EvoTrees

struct HazardFitFailure <: Exception
    message::String
end
Base.showerror(io::IO, failure::HazardFitFailure) = print(io, failure.message)

"""Negative log likelihood and its first/second derivatives for an interval death."""
function cloglog_terms(eta::Real, died::Bool)
    isfinite(eta) || throw(ArgumentError("Nonfinite interval log hazard"))
    eta > log(floatmax(Float64)) && return died ? (0.0, 0.0, 0.0) : (Inf, Inf, Inf)
    u = exp(Float64(eta))
    !died && return (u, u, u)
    u < 1e-4 && return (-eta + u / 2 - u^2 / 24,
        -1 + u / 2 - u^2 / 12, u / 2 - u^2 / 6)
    probability = -expm1(-u)
    e = exp(-u)
    return (-log(probability), -u * e / probability,
        u * e * (u - probability) / probability^2)
end

function _hazard_data(diameter, survival, years)
    n = length(diameter)
    n == length(survival) == length(years) || throw(DimensionMismatch("Hazard inputs differ"))
    n > 0 || throw(ArgumentError("No hazard observations"))
    all(x -> x isa Real && isfinite(x) && x > 0, diameter) ||
        throw(ArgumentError("Diameters must be positive and finite"))
    all(x -> x isa Real && isfinite(x) && x > 0, years) ||
        throw(ArgumentError("Durations must be positive finite years"))
    all(x -> x in (0, 1), survival) || throw(ArgumentError("Survival must be binary"))
    died = Bool.(1 .- survival)
    0 < count(died) < n || throw(HazardFitFailure("Training requires deaths and survivals"))
    return Float64.(diameter), died, log.(Float64.(years))
end

function _constant_hazard(died, offset)
    lo, hi = -maximum(offset) - 40.0, -minimum(offset) + 20.0
    for _ in 1:100
        mid = (lo + hi) / 2
        score = sum(cloglog_terms(mid + o, d)[2] for (o, d) in zip(offset, died))
        score > 0 ? (hi = mid) : (lo = mid)
    end
    return (lo + hi) / 2
end

function _iw_curvature(knots)
    m = length(knots)
    m >= 3 && all(diff(knots) .> 0) || throw(ArgumentError("Invalid GP knots"))
    h = diff(knots)
    q, r = zeros(m, m - 2), zeros(m - 2, m - 2)
    for j in 1:(m - 2)
        q[j, j] = 1 / h[j]
        q[j + 1, j] = -1 / h[j] - 1 / h[j + 1]
        q[j + 2, j] = 1 / h[j + 1]
        r[j, j] = (h[j] + h[j + 1]) / 3
        j < m - 2 && (r[j, j + 1] = r[j + 1, j] = h[j + 1] / 6)
    end
    curvature = zeros(m, m)
    curvature[2:(m - 1), :] = r \ q'
    return curvature, cholesky(Symmetric(r)).L \ q'
end

function _iw_design(knots, curvature, z)
    m = length(knots)
    basis = zeros(length(z), m)
    for (row, x) in enumerate(z)
        i = clamp(searchsortedlast(knots, x), 1, m - 1)
        boundary = clamp(x, first(knots), last(knots))
        h = knots[i + 1] - knots[i]
        a, b = (knots[i + 1] - boundary) / h, (boundary - knots[i]) / h
        for j in 1:m
            value = a * (j == i) + b * (j == i + 1) +
                ((a^3 - a) * curvature[i, j] + (b^3 - b) * curvature[i + 1, j]) * h^2 / 6
            slope = ((j == i + 1) - (j == i)) / h +
                ((1 - 3a^2) * curvature[i, j] + (3b^2 - 1) * curvature[i + 1, j]) * h / 6
            basis[row, j] = value + (x - boundary) * slope
        end
    end
    return basis
end

abstract type AbstractIntervalHazard <: Function end

struct IntervalSurvivalModel{F<:AbstractIntervalHazard} <: AbstractCoralBehavior
    names::Vector{String}
    models::Vector{F}
    function IntervalSurvivalModel(names, models::Vector{F}) where {F<:AbstractIntervalHazard}
        length(names) == length(models) > 0 ||
            throw(DimensionMismatch("Survival names/functions must be nonempty and aligned"))
        length(unique(names)) == length(names) || throw(ArgumentError("Duplicate functional groups"))
        new{F}(String.(names), models)
    end
end
Base.length(model::IntervalSurvivalModel) = length(model.models)

struct IntegratedWienerHazard <: AbstractIntervalHazard
    center::Float64
    scale::Float64
    knots::Vector{Float64}
    curvature::Matrix{Float64}
    coefficients::Vector{Float64}
    lambda::Float64
    score_norm::Float64
    iterations::Int
    min_diameter::Float64
    max_diameter::Float64
end

"""
    fit_gp_hazard(diameter, survival, years; lambda=100, n_knots=20)

Integrated-Wiener, reduced-rank MAP log-annual-hazard model. Transformations and
quantile knots use only these training rows. The nonlinear part is penalised by
`lambda * integral(f''^2)/2`; constant and linear directions are unpenalised.
No pooled-size clamping or artificial probability bounds are applied.
"""
function fit_gp_hazard(diameter, survival, years; lambda=100.0, n_knots=20,
    max_iterations=120, tolerance=1e-7)
    x, died, offset = _hazard_data(diameter, survival, years)
    isfinite(lambda) && lambda > 0 || throw(ArgumentError("GP lambda must be positive"))
    n_knots >= 3 || throw(ArgumentError("GP requires at least three knots"))
    length(unique(x)) >= 3 || throw(HazardFitFailure("Fewer than three training diameters"))
    lx = log.(x)
    center, scale = mean(lx), std(lx)
    z = (lx .- center) ./ scale
    knots = unique(quantile(z, range(0.005, 0.995; length=n_knots)))
    length(knots) >= 3 || throw(HazardFitFailure("Fewer than three GP quantile knots"))
    length(knots) < n_knots && @warn "Reduced GP quantile knots" requested=n_knots effective=length(knots)
    curvature, roughness = _iw_curvature(knots)
    a = _iw_design(knots, curvature, z)
    penalty = sqrt(lambda) .* roughness
    beta = fill(_constant_hazard(died, offset), length(knots))
    function pieces(b)
        eta = offset .+ a * b
        all(isfinite, eta) || throw(HazardFitFailure("Nonfinite GP linear predictor"))
        terms = [cloglog_terms(e, d) for (e, d) in zip(eta, died)]
        return sum(first.(terms)) + sum(abs2, penalty * b) / 2,
            getindex.(terms, 2), getindex.(terms, 3)
    end
    objective, gradient, weight = pieces(beta)
    for iteration in 1:max_iterations
        score = a' * gradient + penalty' * (penalty * beta)
        score_norm = norm(score, Inf) / length(x)
        score_norm < tolerance && return IntegratedWienerHazard(center, scale, knots,
            curvature, beta, Float64(lambda), score_norm, iteration, extrema(x)...)
        all(isfinite, weight) && all(>=(0), weight) ||
            throw(HazardFitFailure("Invalid GP observed information"))
        root_weight = sqrt.(weight)
        augmented = vcat(a .* root_weight, penalty)
        rank(augmented) == length(beta) || throw(HazardFitFailure("Rank-deficient GP Newton step"))
        rhs = vcat(root_weight .* (a * beta) .-
            [w > 0 ? g / w : 0.0 for (g, w) in zip(gradient, root_weight)],
            zeros(size(penalty, 1)))
        proposal = qr(augmented) \ rhs
        accepted = false
        for backtrack in 0:39
            next = beta .+ 0.5^backtrack .* (proposal .- beta)
            next_objective, next_gradient, next_weight = pieces(next)
            if isfinite(next_objective) && next_objective <= objective + 1e-12 * max(1, abs(objective))
                beta, objective, gradient, weight = next, next_objective, next_gradient, next_weight
                accepted = true
                break
            end
        end
        accepted || throw(HazardFitFailure("GP line search failed"))
    end
    throw(HazardFitFailure("GP did not converge within $max_iterations iterations"))
end

abstract type IntervalCloglogLoss <: EvoTrees.GradientRegression end
EvoTrees.gradreg_grad_hess(::Type{IntervalCloglogLoss}, eta, died) =
    cloglog_terms(eta, died == 1)[2:3]

struct EvoTreeHazard <: AbstractIntervalHazard
    tree::EvoTrees.EvoTree{IntervalCloglogLoss,1}
    min_diameter::Float64
    max_diameter::Float64
end

"""
    fit_evotree_hazard(diameter, survival, years; nrounds=100, max_depth=2, ...)

CPU boosting of the exact cloglog interval-death likelihood. Duration offsets
remain in the training cache, not in diameter features or the saved annual
hazard. Uses EvoTrees 0.20.0 internal gradient-regression hooks without changing
its global loss registry. Version changes require adapter revalidation.
"""
function fit_evotree_hazard(diameter, survival, years; nrounds=100, max_depth=2,
    L2=1.0, eta=0.05, min_weight=10.0, nbins=64, seed=20261103)
    Base.pkgversion(EvoTrees) == v"0.20.0" || error("Cloglog adapter requires EvoTrees 0.20.0")
    x, died, offset = _hazard_data(diameter, survival, years)
    nrounds > 0 || throw(ArgumentError("Boosting rounds must be positive"))
    params = EvoTrees.EvoTreeRegressor(; loss=:mse, nrounds, max_depth, L2, eta,
        min_weight, nbins, seed, rowsample=1.0, colsample=1.0, device=:cpu)
    template, cache = EvoTrees.init(params, reshape(log.(x), :, 1), Float32.(died))
    bias = Float32[_constant_hazard(died, offset)]
    tree = EvoTrees.EvoTree{IntervalCloglogLoss,1}(IntervalCloglogLoss, 1, bias, template.info)
    cache.pred .= transpose(Float32.(offset .+ only(bias)))
    for _ in 1:nrounds
        EvoTrees.grow_evotree!(tree, cache, params)
        all(isfinite, cache.pred) || throw(HazardFitFailure("Nonfinite boosted interval log hazard"))
    end
    tree.info[:likelihood] = "cloglog_interval_death"
    tree.info[:duration_offset] = "log(years); training only; stored predictor is annual log hazard"
    return EvoTreeHazard(tree, extrema(x)...)
end

function _annual_log_hazard(model::IntegratedWienerHazard, diameter)
    z = (log.(Float64.(diameter)) .- model.center) ./ model.scale
    return _iw_design(model.knots, model.curvature, z) * model.coefficients
end
_annual_log_hazard(model::EvoTreeHazard, diameter) =
    Float64.(EvoTrees.predict(model.tree, reshape(log.(Float64.(diameter)), :, 1)))

"""Annual and interval predictions plus explicit training-support/exact-boundary diagnostics."""
function predict_hazard(model::AbstractIntervalHazard, diameter, years=ones(length(diameter)))
    length(diameter) == length(years) || throw(DimensionMismatch("Prediction inputs differ"))
    all(x -> x isa Real && isfinite(x) && x > 0, diameter) ||
        throw(ArgumentError("Prediction diameters must be positive and finite"))
    all(x -> x isa Real && isfinite(x) && x > 0, years) ||
        throw(ArgumentError("Prediction durations must be positive finite years"))
    hazard = _annual_log_hazard(model, diameter)
    all(isfinite, hazard) || throw(HazardFitFailure("Nonfinite predicted annual log hazard"))
    annual = exp.(-exp.(hazard))
    interval = exp.(-exp.(hazard .+ log.(years)))
    outside = (diameter .< model.min_diameter) .| (diameter .> model.max_diameter)
    boundary = (interval .== 0) .| (interval .== 1)
    return (; annual, interval, log_hazard=hazard, outside_training_support=outside,
        numerical_probability_boundary=boundary)
end

function (model::AbstractIntervalHazard)(diameter::AbstractFloat)::Float32
    isfinite(diameter) && diameter >= 0 || throw(ArgumentError("Invalid simulation diameter"))
    diameter == 0 && return 0.0f0
    return Float32(only(predict_hazard(model, [diameter]).annual))
end

# ---------------------------------------------------------------------------------------------
# Allocation-free survival kernels (AOT / juliac --trim=safe friendly).
#
# `predict_hazard` (above) is the validated reference; it builds a design matrix and result
# NamedTuple on every call, which dominates run time when Kora's per-colony survival loop calls it
# one colony at a time. The kernels below evaluate the same expression per diameter with plain
# scalar loops over concretely typed fields: no closures, no abstract containers, no allocation,
# so they are type-stable and trim-verifiable. Agreement with the reference is tested.
# ---------------------------------------------------------------------------------------------

"""Annual log hazard of an `IntegratedWienerHazard` at one log-diameter (same arithmetic as `_iw_design` * coefficients)."""
@inline function _iw_log_hazard(model::IntegratedWienerHazard, log_diameter::Float64)::Float64
    knots = model.knots
    curvature = model.curvature
    coefficients = model.coefficients
    m = length(knots)
    x = (log_diameter - model.center) / model.scale
    i = clamp(searchsortedlast(knots, x), 1, m - 1)
    boundary = clamp(x, first(knots), last(knots))
    h = knots[i + 1] - knots[i]
    a, b = (knots[i + 1] - boundary) / h, (boundary - knots[i]) / h
    total = 0.0
    @inbounds for j in 1:m
        value = a * (j == i) + b * (j == i + 1) +
            ((a^3 - a) * curvature[i, j] + (b^3 - b) * curvature[i + 1, j]) * h^2 / 6
        slope = ((j == i + 1) - (j == i)) / h +
            ((1 - 3a^2) * curvature[i, j] + (3b^2 - 1) * curvature[i + 1, j]) * h / 6
        total += (value + (x - boundary) * slope) * coefficients[j]
    end
    return total
end

"""
    annual_survival_f64(model, diameter::Float64)::Float64

Annual survival probability (the `annual` field of `predict_hazard`) for one positive finite
diameter, without allocation. Throws like `predict_hazard` for invalid diameters or a nonfinite
hazard.
"""
@inline function annual_survival_f64(model::IntegratedWienerHazard, diameter::Float64)::Float64
    (isfinite(diameter) && diameter > 0) ||
        throw(ArgumentError("Prediction diameters must be positive and finite"))
    hazard = _iw_log_hazard(model, log(diameter))
    isfinite(hazard) || throw(HazardFitFailure("Nonfinite predicted annual log hazard"))
    return exp(-exp(hazard))
end
# Other interval-hazard families (EvoTrees) keep the reference path.
@inline annual_survival_f64(model::AbstractIntervalHazard, diameter::Float64)::Float64 =
    only(predict_hazard(model, [diameter]).annual)

"""True when `diameter` lies outside the model's training range (as `predict_hazard`'s `outside_training_support`)."""
@inline outside_training_support(model::AbstractIntervalHazard, diameter::Float64)::Bool =
    (diameter < model.min_diameter) | (diameter > model.max_diameter)

"""
    annual_survival!(out, model, diameters)

Batched annual survival: `out[i]` = survival probability for `diameters[i]` (0 for a zero
diameter, as the callable model does). One call per group per year replaces one `predict_hazard`
call per colony.
"""
function annual_survival!(
    out::AbstractVector{Float32}, model::AbstractIntervalHazard, diameters::AbstractVector{Float32}
)::Nothing
    length(out) == length(diameters) || throw(DimensionMismatch("Output and diameters differ"))
    @inbounds for i in eachindex(out, diameters)
        d = diameters[i]
        (isfinite(d) && d >= 0) || throw(ArgumentError("Invalid simulation diameter"))
        out[i] = d == 0 ? 0.0f0 : Float32(annual_survival_f64(model, Float64(d)))
    end
    return nothing
end

"""
Background survival for interval-hazard models: same random stream (one `rand(rng, Float32)` per
colony, in order) and same decisions as the generic per-colony `survival!`, but with the
allocation-free kernel.
"""
function survival!(
    model::AbstractIntervalHazard, diam::AbstractVector{Float32}, rng::AbstractRNG
)::Nothing
    probabilities = Vector{Float32}(undef, length(diam))
    annual_survival!(probabilities, model, diam)
    @inbounds for i in eachindex(diam, probabilities)
        diam[i] *= rand(rng, Float32) < probabilities[i]
    end
    return nothing
end

model_description(::IntegratedWienerHazard) = "Integrated-Wiener GP/MAP interval hazard"
model_description(::EvoTreeHazard) = "EvoTrees exact cloglog interval hazard"
