# ============================================================
#  bench_voxelize_gpu.jl
#  Correctness + perf for voxelize_sparse_gpu vs the threaded CPU
#  fine-pass (voxelize(...; sparse=true)).
#
#  Usage:
#    julia --project=. --threads=auto examples/bench_voxelize_gpu.jl cpu     # KA CPU reference
#    julia --project=. --threads=auto examples/bench_voxelize_gpu.jl cuda    # NVIDIA
#    julia --project=. --threads=auto examples/bench_voxelize_gpu.jl metal   # Apple
# ============================================================

using GaSdf
using KernelAbstractions

target = length(ARGS) >= 1 ? ARGS[1] : "cpu"
backend = if target == "cuda"
    using CUDA
    @assert CUDA.functional() "CUDA not functional"
    println("Backend: CUDABackend on $(CUDA.name(CUDA.device()))")
    CUDABackend()
elseif target == "metal"
    using Metal
    @assert Metal.functional() "Metal not functional"
    println("Backend: MetalBackend on $(Metal.device().name)")
    MetalBackend()
else
    println("Backend: KernelAbstractions.CPU (serial reference)")
    CPU()
end

# Test SDF: a swept-helix-ish shape that exercises GA + transcendentals
function test_sdf(p::Vec3)::Float32
    r = sqrt(p[1]^2 + p[2]^2)
    z = p[3]
    helix_r = 18f0 + 4f0 * sin(z * 0.2f0)
    radial  = r - helix_r
    body    = sqrt(radial^2 + (abs(z) - 80f0)^2) - 3f0
    ring    = sqrt(radial^2 + p[3]^2 * 0.04f0) - 5f0
    min(body, ring)
end

bmin = Vec3(-40f0, -40f0, -100f0)
bmax = Vec3( 40f0,  40f0,  100f0)
res  = 0.2f0

# Warm up (compile)
println("Warming up CPU reference ...")
_ = voxelize(test_sdf, bmin, bmax, res; sparse=true)
println("Warming up backend ...")
_ = voxelize_sparse_gpu(test_sdf, bmin, bmax, res; backend=backend)

println("\nTiming ...")
t_cpu = @elapsed g_cpu, xs, ys, zs = voxelize(test_sdf, bmin, bmax, res; sparse=true)
t_gpu = @elapsed g_gpu, _,  _,  _  = voxelize_sparse_gpu(test_sdf, bmin, bmax, res; backend=backend)

# Correctness: compare densified outputs
a = densify(g_cpu); b = densify(g_gpu)
max_diff = maximum(abs.(a .- b))

println("\n=== voxelize fine pass — $(size(g_cpu, 1))×$(size(g_cpu, 2))×$(size(g_cpu, 3)) @ $(res)mm ===")
println("CPU (threaded fine pass) : $(round(t_cpu, digits=3)) s")
println("$target backend fine pass : $(round(t_gpu, digits=3)) s  (speedup ×$(round(t_cpu/t_gpu, digits=1)))")
println("Max |Δ| : $max_diff")
