# Lux-free MLP annual-hazard family. Mirrors the GP (`IntegratedWienerHazard`) interface.
# Serialization (`save_mlp_survival` / `load_mlp_survival`) is provided by ext/SafeTensorsExt.jl.

"""Total linear-predictor clamp used in training and prediction: eta in [`MLP_ETA_MIN`, `MLP_ETA_MAX`]."""
const MLP_ETA_MIN = -20.0
const MLP_ETA_MAX = 8.0

"""
    MLPSurvival(weights, biases; r0, input_center, input_scale, min_diameter, max_diameter, metadata=Dict{String,String}())

Tanh multilayer perceptron for the annual cloglog log hazard of one functional group.

- `weights[k]` is `(out, in)` (Lux layout); `biases[k]` has length `out`. Hidden activation is
  `tanh`; the last layer is linear with a single output; the network has one input.
- Input: `z = (log(diameter) - input_center) / input_scale` (same transform as the GP).
- Annual log hazard: `eta = clamp(net(z) + log(r0), -20, 8)`. Annual survival is `exp(-exp(eta))`;
  an interval of `years` is `exp(-exp(eta + log(years)))`.

Clamping decision: the training clamp `[-20, 8]` applies to `net + offset + log(years)`. For
prediction the clamp is applied to the *annual* eta (years = 1, offset `log(r0)` included) inside
`_annual_log_hazard`, so `predict_hazard(...).log_hazard`, `.annual`, and the fast kernel all see the
same clamped value. The `years` offset of an interval is added afterwards and is not re-clamped.

Arithmetic: parameters are stored as Float32 but evaluated in Float64 (each weight is widened
before use), so the kernel and the reference path agree exactly. `metadata` is for provenance only
and is never read in hot paths.
"""
struct MLPSurvival <: AbstractIntervalHazard
    weights::Vector{Matrix{Float32}}
    biases::Vector{Vector{Float32}}
    r0::Float64
    input_center::Float64
    input_scale::Float64
    min_diameter::Float64
    max_diameter::Float64
    metadata::Dict{String,String}
    function MLPSurvival(weights::Vector{Matrix{Float32}}, biases::Vector{Vector{Float32}};
        r0::Real, input_center::Real, input_scale::Real, min_diameter::Real, max_diameter::Real,
        metadata::Dict{String,String}=Dict{String,String}())
        isempty(weights) && throw(ArgumentError("MLPSurvival needs at least one layer"))
        length(weights) == length(biases) ||
            throw(ArgumentError("weights and biases must have the same number of layers"))
        size(weights[1], 2) == 1 || throw(ArgumentError("MLPSurvival takes a single input"))
        size(weights[end], 1) == 1 || throw(ArgumentError("final layer must have one output"))
        for k in eachindex(weights)
            length(biases[k]) == size(weights[k], 1) ||
                throw(ArgumentError("layer $k: bias length $(length(biases[k])) != output size $(size(weights[k], 1))"))
            k > 1 && size(weights[k], 2) != size(weights[k - 1], 1) &&
                throw(ArgumentError("layer $k input size $(size(weights[k], 2)) != layer $(k - 1) output size $(size(weights[k - 1], 1))"))
            all(isfinite, weights[k]) && all(isfinite, biases[k]) ||
                throw(ArgumentError("layer $k has nonfinite parameters"))
        end
        (isfinite(r0) && r0 > 0) || throw(ArgumentError("r0 must be positive and finite"))
        isfinite(input_center) || throw(ArgumentError("input_center must be finite"))
        (isfinite(input_scale) && input_scale > 0) || throw(ArgumentError("input_scale must be positive and finite"))
        (isfinite(min_diameter) && isfinite(max_diameter) && min_diameter <= max_diameter) ||
            throw(ArgumentError("require finite min_diameter <= max_diameter"))
        return new(weights, biases, Float64(r0), Float64(input_center), Float64(input_scale),
            Float64(min_diameter), Float64(max_diameter), metadata)
    end
end

function MLPSurvival(weights::AbstractVector{<:AbstractMatrix}, biases::AbstractVector{<:AbstractVector}; kwargs...)
    return MLPSurvival(Matrix{Float32}[Matrix{Float32}(w) for w in weights],
        Vector{Float32}[Vector{Float32}(b) for b in biases]; kwargs...)
end

"""Largest layer output width (size of the hidden scratch buffers)."""
_mlp_width(model::MLPSurvival) = maximum(size(w, 1) for w in model.weights)

"""
Clamped annual log hazard at standardised input `z`, using caller-provided scratch vectors `a`, `b`
(length >= `_mlp_width(model)`). Allocation-free; Float64 arithmetic on Float32 parameters.
"""
@inline function _mlp_eta!(model::MLPSurvival, z::Float64, a::Vector{Float64}, b::Vector{Float64})::Float64
    weights, biases = model.weights, model.biases
    nl = length(weights)
    w1 = weights[1]; b1 = biases[1]
    n = size(w1, 1)
    @inbounds for j in 1:n
        a[j] = nl == 1 ? 0.0 : tanh(Float64(w1[j, 1]) * z + Float64(b1[j]))
    end
    if nl == 1
        eta = Float64(w1[1, 1]) * z + Float64(b1[1])
        return clamp(eta + log(model.r0), MLP_ETA_MIN, MLP_ETA_MAX)
    end
    @inbounds for l in 2:nl-1
        w = weights[l]; bl = biases[l]
        m = size(w, 1)
        for j in 1:m
            s = Float64(bl[j])
            for i in 1:n
                s += Float64(w[j, i]) * a[i]
            end
            b[j] = tanh(s)
        end
        a, b = b, a
        n = m
    end
    w = weights[nl]; s = Float64(biases[nl][1])
    @inbounds for i in 1:n
        s += Float64(w[1, i]) * a[i]
    end
    return clamp(s + log(model.r0), MLP_ETA_MIN, MLP_ETA_MAX)
end

@inline _mlp_input(model::MLPSurvival, log_diameter::Float64) =
    (log_diameter - model.input_center) / model.input_scale

function _annual_log_hazard(model::MLPSurvival, diameter)
    a = Vector{Float64}(undef, _mlp_width(model)); b = similar(a)
    return Float64[_mlp_eta!(model, _mlp_input(model, log(Float64(d))), a, b) for d in diameter]
end

"""
    annual_survival_f64(model::MLPSurvival, diameter::Float64)::Float64

Same value as `predict_hazard(model, [diameter]).annual`. This convenience method allocates two
small scratch vectors per call (2 x max layer width Float64); the batched `annual_survival!` /
`survival!` allocate them once per batch and are allocation-free per colony.
"""
function annual_survival_f64(model::MLPSurvival, diameter::Float64)::Float64
    (isfinite(diameter) && diameter > 0) ||
        throw(ArgumentError("Prediction diameters must be positive and finite"))
    a = Vector{Float64}(undef, _mlp_width(model)); b = similar(a)
    return exp(-exp(_mlp_eta!(model, _mlp_input(model, log(diameter)), a, b)))
end

"""
    MLPScratch(model::MLPSurvival)

Caller-owned scratch buffers for the allocation-free single-call method
`annual_survival_f64(model, diameter, scratch)`. A scratch belongs to the task that created it:
using it from another task throws an `ArgumentError`, because two tasks sharing one scratch would
race silently. Give each task its own with `copy(scratch)` (the copy is the only allocation).
"""
struct MLPScratch
    a::Vector{Float64}
    b::Vector{Float64}
    owner::Task
end
MLPScratch(model::MLPSurvival) = MLPScratch(Vector{Float64}(undef, _mlp_width(model)),
    Vector{Float64}(undef, _mlp_width(model)), current_task())
"""Fresh scratch of the same size, owned by the calling task."""
Base.copy(s::MLPScratch) = MLPScratch(similar(s.a), similar(s.b), current_task())

"""
    annual_survival_f64(model::MLPSurvival, diameter::Float64, scratch::MLPScratch)::Float64

Allocation-free form of `annual_survival_f64(model, diameter)`; identical value. Throws if `scratch`
is owned by a different task (use `copy(scratch)`) or is smaller than the model's widest layer.
"""
function annual_survival_f64(model::MLPSurvival, diameter::Float64, scratch::MLPScratch)::Float64
    scratch.owner === current_task() ||
        throw(ArgumentError("MLPScratch is owned by another task; use copy(scratch) in this task"))
    length(scratch.a) >= _mlp_width(model) ||
        throw(ArgumentError("MLPScratch is smaller than the model's widest layer"))
    (isfinite(diameter) && diameter > 0) ||
        throw(ArgumentError("Prediction diameters must be positive and finite"))
    return exp(-exp(_mlp_eta!(model, _mlp_input(model, log(diameter)), scratch.a, scratch.b)))
end

function annual_survival!(
    out::AbstractVector{Float32}, model::MLPSurvival, diameters::AbstractVector{Float32}
)::Nothing
    length(out) == length(diameters) || throw(DimensionMismatch("Output and diameters differ"))
    a = Vector{Float64}(undef, _mlp_width(model)); b = similar(a)
    @inbounds for i in eachindex(out, diameters)
        d = diameters[i]
        (isfinite(d) && d >= 0) || throw(ArgumentError("Invalid simulation diameter"))
        out[i] = d == 0 ? 0.0f0 :
            Float32(exp(-exp(_mlp_eta!(model, _mlp_input(model, log(Float64(d))), a, b))))
    end
    return nothing
end

"""
    save_mlp_survival(path, model::MLPSurvival)

Write `model` as a safetensors file (requires `using SafeTensors`; method in `SafeTensorsExt`).
"""
function save_mlp_survival end

"""
    load_mlp_survival(path)::MLPSurvival

Read and strictly validate a file written by `save_mlp_survival` (requires `using SafeTensors`).
Throws `ArgumentError` on any format violation.
"""
function load_mlp_survival end

model_description(::MLPSurvival) = "Tanh MLP cloglog interval hazard"
