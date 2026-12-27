# build/wasm_build.jl -- Compile Kora.jl to WebAssembly (WasmGC) via WasmTarget.jl.
#
# Usage (from Kora.jl root, Julia 1.12 or 1.13):
#   julia --project=build -e 'using Pkg; Pkg.instantiate()'
#   julia --project=build build/wasm_build.jl [output_dir]
#
# Writes <output_dir>/kora.wasm (default: build/dist/wasm). See wasm_main.jl for
# the entry points and host protocol. The module imports three diagnostic
# functions from "dart" and needs a browser with WebAssembly GC and exnref
# exception handling (Chrome 137+, Firefox 131+, Safari 18.4+).
#
# Compilation is trim-verified: any construct that cannot be lowered fails the
# build rather than producing a module that traps at runtime.

using WasmTarget

include(joinpath(@__DIR__, "wasm_main.jl"))

out_dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "dist", "wasm")
out_path = joinpath(out_dir, "kora.wasm")
mkpath(out_dir)

t = @elapsed bytes = WasmTarget.compile([
    WasmTarget.Entry(KoraWasm.kora_init, ()),
    WasmTarget.Entry(KoraWasm.kora_run, (Int64,))
])
write(out_path, bytes)
@info "Written $out_path" size_kb = length(bytes) >>> 10 seconds = round(t; digits=1)
