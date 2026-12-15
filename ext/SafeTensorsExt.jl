module SafeTensorsExt

using SafeTensors
using Kora
using Kora: MLPSurvival, JSON

const FORMAT_VERSION = "1"
# Header keys owned by the format; every other header key is carried through as model.metadata.
const RESERVED = ("format_version", "architecture", "input_transform", "training_diameter_range", "r0")

_fail(msg) = throw(ArgumentError("MLPSurvival safetensors: " * msg))

function _layer_sizes(model::MLPSurvival)
    return vcat(size(model.weights[1], 2), [size(w, 1) for w in model.weights])
end

function Kora.save_mlp_survival(path::AbstractString, model::MLPSurvival)
    for k in keys(model.metadata)
        k in RESERVED && _fail("metadata key \"$k\" is reserved")
    end
    tensors = Dict{String,Array{Float32}}()
    for (k, (w, b)) in enumerate(zip(model.weights, model.biases))
        tensors["layer_$k.weight"] = Matrix{Float32}(w)
        tensors["layer_$k.bias"] = Vector{Float32}(b)
    end
    meta = Dict{String,String}(model.metadata)
    meta["format_version"] = FORMAT_VERSION
    meta["architecture"] = JSON.json(Dict("layer_sizes" => _layer_sizes(model),
        "activation" => "tanh", "link" => "cloglog"))
    meta["r0"] = repr(model.r0)
    meta["input_transform"] = JSON.json(Dict("kind" => "log_diameter_zscore",
        "center" => model.input_center, "scale" => model.input_scale))
    meta["training_diameter_range"] = JSON.json(Dict("min" => model.min_diameter, "max" => model.max_diameter))
    tmp = string(path, ".tmp", getpid())
    try
        SafeTensors.serialize(tmp, tensors, meta)
        mv(tmp, path; force=true)
    finally
        isfile(tmp) && rm(tmp)
    end
    return path
end

function _parse_json(meta, key)
    haskey(meta, key) || _fail("missing metadata \"$key\"")
    try
        parsed = JSON.parse(meta[key])
        parsed isa AbstractDict || error("not an object")
        return parsed
    catch
        _fail("metadata \"$key\" is not a valid JSON object")
    end
end

function _number(d, key, what)
    haskey(d, key) && d[key] isa Real && !(d[key] isa Bool) || _fail("$what missing numeric \"$key\"")
    return Float64(d[key])
end

function Kora.load_mlp_survival(path::AbstractString)
    isfile(path) || _fail("file not found: $path")
    local data, meta
    try
        data = SafeTensors.deserialize(path)
        m = data.metadata
        meta = m === nothing ? Dict{String,String}() : Dict{String,String}(m)
    catch err
        err isa ArgumentError && rethrow()
        _fail("cannot read safetensors file ($(sprint(showerror, err)))")
    end
    get(meta, "format_version", nothing) == FORMAT_VERSION ||
        _fail("unsupported or missing format_version (expected \"$FORMAT_VERSION\")")
    arch = _parse_json(meta, "architecture")
    get(arch, "activation", nothing) == "tanh" || _fail("architecture activation must be \"tanh\"")
    get(arch, "link", nothing) == "cloglog" || _fail("architecture link must be \"cloglog\"")
    sizes_raw = get(arch, "layer_sizes", nothing)
    (sizes_raw isa AbstractVector && length(sizes_raw) >= 2 &&
        all(s -> s isa Integer && !(s isa Bool) && s >= 1, sizes_raw)) ||
        _fail("architecture layer_sizes must be a list of >= 2 positive integers")
    sizes = Int.(sizes_raw)
    sizes[1] == 1 && sizes[end] == 1 || _fail("layer_sizes must start and end with 1")
    nlayers = length(sizes) - 1

    expected = Set(vcat(["layer_$k.weight" for k in 1:nlayers], ["layer_$k.bias" for k in 1:nlayers]))
    present = Set(string.(keys(data)))
    for name in sort!(collect(setdiff(expected, present)))
        _fail("missing tensor \"$name\"")
    end
    for name in sort!(collect(setdiff(present, expected)))
        _fail("unexpected tensor \"$name\" (layers must be numbered contiguously from 1 and match layer_sizes)")
    end

    weights = Matrix{Float32}[]
    biases = Vector{Float32}[]
    for k in 1:nlayers
        w, b = data["layer_$k.weight"], data["layer_$k.bias"]
        eltype(w) == Float32 || _fail("layer_$k.weight has dtype $(eltype(w)), expected Float32")
        eltype(b) == Float32 || _fail("layer_$k.bias has dtype $(eltype(b)), expected Float32")
        ndims(w) == 2 && size(w) == (sizes[k + 1], sizes[k]) ||
            _fail("layer_$k.weight has shape $(size(w)), expected ($(sizes[k + 1]), $(sizes[k]))")
        ndims(b) == 1 && size(b) == (sizes[k + 1],) ||
            _fail("layer_$k.bias has shape $(size(b)), expected ($(sizes[k + 1]),)")
        all(isfinite, w) && all(isfinite, b) || _fail("layer $k contains nonfinite values")
        push!(weights, Array{Float32}(w))
        push!(biases, Array{Float32}(b))
    end

    haskey(meta, "r0") || _fail("missing metadata \"r0\"")
    r0 = tryparse(Float64, meta["r0"])
    (r0 !== nothing && isfinite(r0) && r0 > 0) || _fail("r0 must be a positive finite number")
    tr = _parse_json(meta, "input_transform")
    get(tr, "kind", nothing) == "log_diameter_zscore" || _fail("input_transform kind must be \"log_diameter_zscore\"")
    center, scale = _number(tr, "center", "input_transform"), _number(tr, "scale", "input_transform")
    (isfinite(center) && isfinite(scale) && scale > 0) || _fail("input_transform needs finite center and positive scale")
    rng = _parse_json(meta, "training_diameter_range")
    lo, hi = _number(rng, "min", "training_diameter_range"), _number(rng, "max", "training_diameter_range")
    (isfinite(lo) && isfinite(hi) && lo <= hi) || _fail("training_diameter_range needs finite min <= max")

    extra = Dict{String,String}(k => v for (k, v) in meta if !(k in RESERVED))
    return MLPSurvival(weights, biases; r0, input_center=center, input_scale=scale,
        min_diameter=lo, max_diameter=hi, metadata=extra)
end

end
