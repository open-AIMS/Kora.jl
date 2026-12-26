# build/wasm_main.jl -- WebAssembly entry points, compiled by build/wasm_build.jl.
#
# Runs the same simulation code as kora-worker (worker_main.jl) over the same
# wire layout, so the in-browser build and kora-server cannot drift apart.
#
# Host protocol (little-endian, through the exported linear `memory`):
#   1. kora_init()            sizes the memory and returns the result offset
#   2. write WORKER_PARAMS_BYTES of parameters at offset 0
#   3. kora_run(seed)         returns 0; WORKER_RESULT_BYTES are at the result offset

# Wrapped so worker_main.jl's `@main` does not make Julia run the worker's
# command-line entry point when the build script finishes.
module WorkerHost
include(joinpath(@__DIR__, "worker_main.jl"))
end

module KoraWasm

using Kora
using Random: Xoshiro
using WasmTarget
import SpecialFunctions

using ..WorkerHost.KoraWorker: KoraWorker, WORKER_PARAMS_BYTES, WORKER_RESULT_BYTES

# Wasm has no libm, so SpecialFunctions' `erfc` ccall cannot be linked. Maclaurin
# series for erf near zero, Laplace continued fraction in the tail (relative
# error ~1e-13 against libm over [-8, 20]).
function erfc_series(x::Float64)::Float64
    isnan(x) && return x
    ax = abs(x)
    if ax < 2.0
        term = x
        acc = x
        x2 = x * x
        for n in 1:60
            term *= -x2 / n
            acc += term / (2n + 1)
        end
        return 1.0 - 1.1283791670955126 * acc
    end
    cf = ax
    for n in 80:-1:1
        cf = ax + (n / 2) / cf
    end
    tail = exp(-ax * ax) * 0.5641895835477563 / cf
    return x > 0 ? tail : 2.0 - tail
end

WasmTarget.@wasm_overlay SpecialFunctions.erfc(x::Float64) = erfc_series(x)

# Models are baked into the module: there is no filesystem in the browser.
const _MODEL_DIR = joinpath(@__DIR__, "..", "assets", "models")
const GROWTH_MODELS = Kora.load_models(
    joinpath(_MODEL_DIR, "offshore_north_growth_models.json")
)::Kora.PolyGrowthModel{Float32}
const SURVIVAL_MODELS = Kora.load_models(
    joinpath(_MODEL_DIR, "offshore_north_survival_models.json")
)::Kora.PolySurvivalModel{Float32}

const RESULT_OFFSET = Int32(8 * cld(WORKER_PARAMS_BYTES, 8))

function kora_init()::Int32
    WasmTarget.linear_mem_ensure!(RESULT_OFFSET + Int32(WORKER_RESULT_BYTES))
    return RESULT_OFFSET
end

function kora_run(seed::Int64)::Int32
    KoraWorker._growth_ref[] = GROWTH_MODELS
    KoraWorker._survival_ref[] = SURVIVAL_MODELS

    bytes = Vector{UInt8}(undef, WORKER_PARAMS_BYTES)
    for i in 1:WORKER_PARAMS_BYTES
        bytes[i] = WasmTarget.linear_mem_load_u8(Int32(i - 1))
    end

    result = KoraWorker.run_simulation(KoraWorker.parse_params(bytes), Xoshiro(seed))
    for i in 1:WORKER_RESULT_BYTES
        WasmTarget.linear_mem_store_u8!(RESULT_OFFSET + Int32(i - 1), result[i])
    end
    return Int32(0)
end

end  # module KoraWasm
