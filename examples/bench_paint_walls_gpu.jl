# ============================================================
#  bench_paint_walls_gpu.jl
#  Correctness + perf test for paint_helix_walls_sparse_gpu.
#
#  Usage:
#    julia --project=. --threads=auto examples/bench_paint_walls_gpu.jl cpu     # KA CPU reference
#    julia --project=. --threads=auto examples/bench_paint_walls_gpu.jl cuda    # NVIDIA
#    julia --project=. --threads=auto examples/bench_paint_walls_gpu.jl metal   # Apple
#
#  Compares to paint_helix_walls_sparse (threaded CPU) for correctness
#  and prints speedup.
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

# ── Test scene: ~50 channels × ~200 motors each, mimicking a chamber helix ────
nx, ny, nz   = 500, 500, 1000
xs = collect(Float32, range(-50f0, 50f0, length=nx))
ys = collect(Float32, range(-50f0, 50f0, length=ny))
zs = collect(Float32, range(  0f0, 200f0, length=nz))
n_channels   = 50
n_motors_per = 200
r_bound      = 3f0
prof         = profile_rect(0.5f0, 0.5f0)

all_frames = [[Motor(Vec3(20cos(2π*c/n_channels + i*0.04f0),
                          20sin(2π*c/n_channels + i*0.04f0),
                          1f0*i),
                     make_rotor(Bivec3(1f0, 0f0, 0f0), 0.5f0))
               for i in 0:n_motors_per-1]
              for c in 1:n_channels]

# ── Warm-up + timing ───────────────────────────────────────────────────────────
println("Warming up CPU reference ...")
_ = paint_helix_walls_sparse(xs, ys, zs, all_frames, prof, r_bound)
println("Warming up GPU port ...")
_ = paint_helix_walls_sparse_gpu(xs, ys, zs, all_frames, prof, r_bound; backend=backend)

println("\nTiming ...")
t_cpu = @elapsed ref = paint_helix_walls_sparse(xs, ys, zs, all_frames, prof, r_bound)
t_gpu = @elapsed gpu = paint_helix_walls_sparse_gpu(xs, ys, zs, all_frames, prof, r_bound; backend=backend)

# ── Correctness ────────────────────────────────────────────────────────────────
function compare(ref, gpu, n)
    max_diff = 0f0; n_match = 0
    for c in 1:n
        a = densify(ref[c]); b = densify(gpu[c])
        d = maximum(abs.(a .- b))
        max_diff = max(max_diff, d)
        d < 1f-4 && (n_match += 1)
    end
    max_diff, n_match
end
max_diff, n_match = compare(ref, gpu, n_channels)

println("\n=== paint_helix_walls — $n_channels ch × $n_motors_per motors ===")
println("CPU (threaded) : $(round(t_cpu, digits=3)) s")
println("$target backend : $(round(t_gpu, digits=3)) s  (speedup ×$(round(t_cpu/t_gpu, digits=1)))")
println("Channels matching ref : $n_match / $n_channels   (max |Δ| = $max_diff)")
