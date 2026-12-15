using Test, Kora, Random, SafeTensors

# Hand-written reference forward pass (Lux is not a dependency): tanh hidden layers, linear scalar output.
function ref_net(weights, biases, z)
    h = [z]
    for k in eachindex(weights)
        h = Float64.(weights[k]) * h .+ Float64.(biases[k])
        k < length(weights) && (h = tanh.(h))
    end
    return only(h)
end
ref_eta(m, d) = clamp(ref_net(m.weights, m.biases, (log(d) - m.input_center) / m.input_scale) + log(m.r0), -20.0, 8.0)

function make_mlp(rng=Xoshiro(7); sizes=[1, 8, 6, 1], scale=1.0f0, r0=0.2, meta=Dict("seed" => "7", "hidden" => "8,6"))
    ws = [scale .* randn(rng, Float32, sizes[k + 1], sizes[k]) for k in 1:length(sizes) - 1]
    bs = [scale .* randn(rng, Float32, sizes[k + 1]) for k in 1:length(sizes) - 1]
    return MLPSurvival(ws, bs; r0, input_center=1.5, input_scale=0.7, min_diameter=2.0, max_diameter=90.0, metadata=meta)
end

@testset "MLPSurvival" begin
    m = make_mlp()
    kw = (; r0=0.2, input_center=0.0, input_scale=1.0, min_diameter=1.0, max_diameter=2.0)

    @testset "constructor validation" begin
        w, b = [ones(Float32, 3, 1), ones(Float32, 1, 3)], [zeros(Float32, 3), zeros(Float32, 1)]
        @test MLPSurvival(w, b; kw...) isa MLPSurvival
        @test_throws ArgumentError MLPSurvival(Matrix{Float32}[], Vector{Float32}[]; kw...)
        @test_throws ArgumentError MLPSurvival(w, b[1:1]; kw...)
        @test_throws ArgumentError MLPSurvival([ones(Float32, 3, 2), ones(Float32, 1, 3)], b; kw...)   # two inputs
        @test_throws ArgumentError MLPSurvival([ones(Float32, 3, 1), ones(Float32, 2, 3)], [zeros(Float32, 3), zeros(Float32, 2)]; kw...)  # two outputs
        @test_throws ArgumentError MLPSurvival([ones(Float32, 3, 1), ones(Float32, 1, 4)], b; kw...)   # chain mismatch
        @test_throws ArgumentError MLPSurvival(w, [zeros(Float32, 2), zeros(Float32, 1)]; kw...)       # bias length
        @test_throws ArgumentError MLPSurvival([Float32[NaN; 1; 1;;], ones(Float32, 1, 3)], b; kw...)
        @test_throws ArgumentError MLPSurvival(w, [zeros(Float32, 3), Float32[Inf]]; kw...)
        for bad in (merge(kw, (; r0=0.0)), merge(kw, (; r0=-1.0)), merge(kw, (; r0=NaN)),
            merge(kw, (; input_scale=0.0)), merge(kw, (; input_center=Inf)),
            merge(kw, (; min_diameter=3.0, max_diameter=2.0)), merge(kw, (; max_diameter=NaN)))
            @test_throws ArgumentError MLPSurvival(w, b; bad...)
        end
    end

    @testset "reference forward pass, kernel and predict_hazard agree" begin
        for model in (m, make_mlp(Xoshiro(3); sizes=[1, 5, 1]), make_mlp(Xoshiro(4); sizes=[1, 1]),
            make_mlp(Xoshiro(5); sizes=[1, 4, 4, 4, 1]))
            d = exp.(range(log(0.5), log(300); length=40))
            p = predict_hazard(model, d)
            @test p.log_hazard ≈ ref_eta.(Ref(model), d) rtol=1e-12 atol=1e-12
            @test p.annual ≈ exp.(-exp.(p.log_hazard))
            @test all(annual_survival_f64.(Ref(model), d) .== p.annual)
            yrs = fill(0.5, length(d))
            @test predict_hazard(model, d, yrs).interval ≈ exp.(-exp.(p.log_hazard .+ log(0.5)))
        end
    end

    @testset "clamping is shared by reference and kernel" begin
        hi = make_mlp(Xoshiro(1); scale=40.0f0)
        d = [0.5, 3.0, 20.0, 150.0]
        p = predict_hazard(hi, d)
        @test all(-20.0 .<= p.log_hazard .<= 8.0)
        @test any(x -> x == 8.0 || x == -20.0, p.log_hazard)
        @test all(annual_survival_f64.(Ref(hi), d) .== p.annual)
        @test p.log_hazard ≈ ref_eta.(Ref(hi), d) rtol=1e-12
    end

    @testset "support, errors, batch, callable" begin
        @test !outside_training_support(m, 2.0) && !outside_training_support(m, 90.0)
        @test outside_training_support(m, prevfloat(2.0)) && outside_training_support(m, nextfloat(90.0))
        @test predict_hazard(m, [1.0, 2.0, 90.0, 91.0]).outside_training_support == [true, false, false, true]
        @test_throws ArgumentError annual_survival_f64(m, 0.0)
        @test_throws ArgumentError annual_survival_f64(m, NaN)
        @test_throws ArgumentError predict_hazard(m, [-1.0])
        d32 = Float32[0, 1, 2.5, 10, 55, 200]
        out = similar(d32)
        @test annual_survival!(out, m, d32) === nothing
        @test out[1] == 0.0f0
        @test out[2:end] == Float32.(predict_hazard(m, Float64.(d32[2:end])).annual)
        @test m(10.0) == out[4] && m(0.0) == 0.0f0
        @test_throws DimensionMismatch annual_survival!(zeros(Float32, 2), m, d32)
        @test_throws ArgumentError annual_survival!(out, m, Float32[1, NaN, 1, 1, 1, 1])
        # survival! draws one Float32 per colony and zeroes the dead
        diam = copy(d32); rng = Xoshiro(11)
        Kora.survival!(m, diam, rng)
        rng2 = Xoshiro(11)
        @test diam == [d32[i] * (rand(rng2, Float32) < out[i]) for i in eachindex(d32)]
        @test Kora.model_description(m) isa String
    end

    @testset "allocations" begin
        a = Vector{Float64}(undef, Kora._mlp_width(m)); b = similar(a)
        Kora._mlp_eta!(m, 0.3, a, b)
        @test (@allocated Kora._mlp_eta!(m, 0.3, a, b)) == 0
        d32 = rand(Xoshiro(2), Float32, 1000) .* 100 .+ 1; out = similar(d32)
        annual_survival!(out, m, d32)
        # Scratch (2 vectors) is allocated once per batch, independent of batch length.
        small, large = @allocated(annual_survival!(view(out, 1:10), m, view(d32, 1:10))),
            @allocated(annual_survival!(out, m, d32))
        @test large <= small + 64
        annual_survival_f64(m, 5.0)
        @test (@allocated annual_survival_f64(m, 5.0)) <= 512   # single-call convenience method: two small scratch vectors
    end

    @testset "MLPScratch: allocation-free, task-owned" begin
        for sizes in ([1, 8, 6, 1], [1, 5, 1], [1, 1])
            mm = make_mlp(; sizes)
            sc = MLPScratch(mm)
            annual_survival_f64(mm, 5.0, sc)
            @test (@allocated annual_survival_f64(mm, 5.0, sc)) == 0
            for d in (0.5, 2.0, 5.0, 40.0, 300.0)
                @test annual_survival_f64(mm, d, sc) == annual_survival_f64(mm, d)
            end
            @test_throws ArgumentError annual_survival_f64(mm, -1.0, sc)
            @test_throws ArgumentError annual_survival_f64(mm, NaN, sc)
        end
        sc = MLPScratch(m)
        # another task must not use it; its own copy works and agrees
        @test fetch(Threads.@spawn try; annual_survival_f64(m, 5.0, sc); :no_error; catch e; e isa ArgumentError; end) === true
        @test fetch(Threads.@spawn annual_survival_f64(m, 5.0, copy(sc))) == annual_survival_f64(m, 5.0)
        # many tasks, each with its own copy, agree with the serial result
        ds = collect(range(1.5, 100.0; length=64))
        serial = [annual_survival_f64(m, d) for d in ds]
        tasks = [Threads.@spawn(let s = copy(sc); [annual_survival_f64(m, d, s) for d in ds]; end) for _ in 1:8]
        @test all(fetch(t) == serial for t in tasks)
        # a copy made in the owning task is itself owned by that task, and is a distinct buffer
        c = copy(sc)
        @test c.a !== sc.a && c.b !== sc.b && length(c.a) == length(sc.a)
        small = MLPScratch(make_mlp(; sizes=[1, 2, 1]))
        @test_throws ArgumentError annual_survival_f64(m, 5.0, small)
    end

    @testset "safetensors round trip" begin
        mktempdir() do dir
            path = joinpath(dir, "m.safetensors")
            @test Kora.save_mlp_survival(path, m) == path
            @test isempty(filter(f -> f != "m.safetensors", readdir(dir)))
            r = Kora.load_mlp_survival(path)
            @test r isa MLPSurvival
            @test r.weights == m.weights && r.biases == m.biases
            @test (r.r0, r.input_center, r.input_scale, r.min_diameter, r.max_diameter) ==
                (m.r0, m.input_center, m.input_scale, m.min_diameter, m.max_diameter)
            @test r.metadata == m.metadata
            d = exp.(range(log(0.5), log(300); length=50))
            @test predict_hazard(r, d).annual == predict_hazard(m, d).annual
            @test predict_hazard(r, d).log_hazard == predict_hazard(m, d).log_hazard
            h = SafeTensors.deserialize(path).metadata
            @test h["format_version"] == "1"
            @test Set(keys(SafeTensors.deserialize(path))) == Set(["layer_1.weight", "layer_1.bias", "layer_2.weight", "layer_2.bias", "layer_3.weight", "layer_3.bias"])
            @test all(eltype(v) == Float32 for (_, v) in SafeTensors.deserialize(path))
            @test h["seed"] == "7"
            # overwrite is allowed and leaves no temp file
            Kora.save_mlp_survival(path, make_mlp(Xoshiro(99)))
            @test length(readdir(dir)) == 1
            # reserved metadata key is rejected on save
            bad = MLPSurvival(m.weights, m.biases; r0=m.r0, input_center=0.0, input_scale=1.0,
                min_diameter=1.0, max_diameter=2.0, metadata=Dict("r0" => "x"))
            @test_throws ArgumentError Kora.save_mlp_survival(joinpath(dir, "b.safetensors"), bad)
        end
    end

    @testset "loader rejections" begin
        sizes = [1, 3, 1]
        good_tensors() = Dict{String,Array}("layer_1.weight" => ones(Float32, 3, 1), "layer_1.bias" => zeros(Float32, 3),
            "layer_2.weight" => ones(Float32, 1, 3), "layer_2.bias" => zeros(Float32, 1))
        good_meta() = Dict{String,String}("format_version" => "1",
            "architecture" => """{"layer_sizes":[1,3,1],"activation":"tanh","link":"cloglog"}""",
            "r0" => "0.2", "input_transform" => """{"kind":"log_diameter_zscore","center":1.0,"scale":2.0}""",
            "training_diameter_range" => """{"min":1.0,"max":50.0}""")
        function write_case(dir, tensors, meta)
            path = joinpath(dir, "case.safetensors")
            SafeTensors.serialize(path, tensors, meta)
            return path
        end
        mktempdir() do dir
            @test Kora.load_mlp_survival(write_case(dir, good_tensors(), good_meta())) isa MLPSurvival
            function rejects(tensors, meta, pattern)
                path = write_case(dir, tensors, meta)
                err = try; Kora.load_mlp_survival(path); nothing; catch e; e; end
                @test err isa ArgumentError
                err isa ArgumentError && @test occursin(Regex(pattern), err.msg)
            end
            @test_throws ArgumentError Kora.load_mlp_survival(joinpath(dir, "absent.safetensors"))
            write(joinpath(dir, "junk.safetensors"), "not a safetensors file at all")
            @test_throws ArgumentError Kora.load_mlp_survival(joinpath(dir, "junk.safetensors"))
            t = good_tensors(); delete!(t, "layer_2.bias"); rejects(t, good_meta(), "missing tensor")
            t = good_tensors(); t["layer_3.weight"] = ones(Float32, 1, 1); rejects(t, good_meta(), "unexpected tensor")
            t = good_tensors(); t["extra"] = ones(Float32, 2); rejects(t, good_meta(), "unexpected tensor")
            # non-contiguous numbering: layer_2 renamed layer_3
            t = good_tensors(); t["layer_3.weight"] = pop!(t, "layer_2.weight"); t["layer_3.bias"] = pop!(t, "layer_2.bias")
            rejects(t, good_meta(), "missing tensor")
            t = good_tensors(); t["layer_1.weight"] = ones(Float32, 4, 1); rejects(t, good_meta(), "shape")
            t = good_tensors(); t["layer_2.bias"] = zeros(Float32, 2); rejects(t, good_meta(), "shape")
            m2 = good_meta(); m2["architecture"] = """{"layer_sizes":[1,3,2],"activation":"tanh","link":"cloglog"}"""
            rejects(good_tensors(), m2, "layer_sizes|shape")
            t = good_tensors(); t["layer_1.weight"] = ones(Float64, 3, 1); rejects(t, good_meta(), "Float32")
            t = good_tensors(); t["layer_1.bias"] = Float16[0, 0, 0]; rejects(t, good_meta(), "Float32")
            t = good_tensors(); t["layer_1.weight"] = Float32[1, NaN, 1][:, :]; rejects(t, good_meta(), "nonfinite")
            t = good_tensors(); t["layer_2.bias"] = Float32[Inf]; rejects(t, good_meta(), "nonfinite")
            for k in ("format_version", "architecture", "r0", "input_transform", "training_diameter_range")
                mm = good_meta(); delete!(mm, k); rejects(good_tensors(), mm, "format_version|missing metadata")
            end
            mm = good_meta(); mm["format_version"] = "2"; rejects(good_tensors(), mm, "format_version")
            mm = good_meta(); mm["architecture"] = "{not json"; rejects(good_tensors(), mm, "architecture")
            mm = good_meta(); mm["architecture"] = """{"layer_sizes":[1,3,1],"activation":"relu","link":"cloglog"}"""; rejects(good_tensors(), mm, "activation")
            mm = good_meta(); mm["architecture"] = """{"layer_sizes":[1,3,1],"activation":"tanh","link":"logit"}"""; rejects(good_tensors(), mm, "link")
            mm = good_meta(); mm["r0"] = "abc"; rejects(good_tensors(), mm, "r0")
            for bad in ("0", "-1", "NaN", "Inf")
                mm = good_meta(); mm["r0"] = bad; rejects(good_tensors(), mm, "r0")
            end
            mm = good_meta(); mm["input_transform"] = """{"kind":"log_diameter_zscore","center":1.0,"scale":0.0}"""; rejects(good_tensors(), mm, "scale")
            mm = good_meta(); mm["input_transform"] = """{"kind":"other","center":1.0,"scale":1.0}"""; rejects(good_tensors(), mm, "kind")
            mm = good_meta(); mm["input_transform"] = """{"kind":"log_diameter_zscore","center":"a","scale":1.0}"""; rejects(good_tensors(), mm, "center")
            mm = good_meta(); mm["training_diameter_range"] = """{"min":5.0,"max":1.0}"""; rejects(good_tensors(), mm, "min")
            # no metadata at all
            path = joinpath(dir, "nometa.safetensors"); SafeTensors.serialize(path, good_tensors())
            @test_throws ArgumentError Kora.load_mlp_survival(path)
        end
    end
end
