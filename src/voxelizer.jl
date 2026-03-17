# ============================================================
#  voxelizer.jl — SDF grid evaluation (CPU + CUDA + Metal)
#
#  Depends on ga_sdf.jl (included below).
#
#  Dependencies :
#    pkg> add LinearAlgebra StaticArrays
#    pkg> add CUDA    # NVIDIA GPUs
#    pkg> add Metal   # Apple Silicon / AMD Mac
# ============================================================

include(joinpath(@__DIR__, "ga_sdf.jl"))
include(joinpath(@__DIR__, "gpu_backend.jl"))

# ─────────────────────────────────────────────────────────────
# KERNELS  (defined only when the corresponding backend is loaded)
# ─────────────────────────────────────────────────────────────

if HAS_CUDA
    @eval begin
        function voxelize_kernel_cuda!(grid, scene_fn, xs, ys, zs, nx, ny, nz)
            idx = (blockIdx().x - 1i32) * blockDim().x + threadIdx().x
            idx > nx * ny * nz && return
            i = ((idx - 1i32) % nx) + 1i32
            j = ((idx - 1i32) ÷ nx % ny) + 1i32
            k = ((idx - 1i32) ÷ (nx * ny)) + 1i32
            @inbounds grid[i, j, k] = scene_fn(Vec3(xs[i], ys[j], zs[k]))
            return
        end
    end
end

if HAS_METAL
    @eval begin
        function voxelize_kernel_metal!(grid, scene_fn, xs, ys, zs, nx, ny, nz)
            idx = Int32(thread_position_in_grid_1d()) + 1i32
            idx > nx * ny * nz && return
            i = ((idx - 1i32) % nx) + 1i32
            j = ((idx - 1i32) ÷ nx % ny) + 1i32
            k = ((idx - 1i32) ÷ (nx * ny)) + 1i32
            @inbounds grid[i, j, k] = scene_fn(Vec3(xs[i], ys[j], zs[k]))
            return
        end
    end
end

# ─────────────────────────────────────────────────────────────
# PUBLIC API
# ─────────────────────────────────────────────────────────────

"""
    voxelize(scene_fn, bbox_min, bbox_max, resolution; use_gpu=true)

Evaluates `scene_fn(p::Vec3)::Float32` on a regular 3D grid.
Returns `(grid::Array{Float32,3}, xs, ys, zs)`.

Backend priority : CUDA > Metal > CPU.
`use_gpu=false` forces CPU regardless of available hardware.
"""
function voxelize(scene_fn, bbox_min::Vec3, bbox_max::Vec3, resolution::Float32;
                  use_gpu::Bool=true)
    xs = Float32.(range(bbox_min[1], bbox_max[1], step=resolution))
    ys = Float32.(range(bbox_min[2], bbox_max[2], step=resolution))
    zs = Float32.(range(bbox_min[3], bbox_max[3], step=resolution))
    nx, ny, nz = length(xs), length(ys), length(zs)
    println("Grid       : $(nx) × $(ny) × $(nz) = $(nx*ny*nz) voxels")

    if use_gpu && GPU_BACKEND === :cuda
        println("Backend    : CUDA  ($(CUDA.name(CUDA.device())))")
        _voxelize_cuda(scene_fn, xs, ys, zs, nx, ny, nz)
    elseif use_gpu && GPU_BACKEND === :metal
        println("Backend    : Metal ($(Metal.device().name))")
        _voxelize_metal(scene_fn, xs, ys, zs, nx, ny, nz)
    else
        use_gpu && GPU_BACKEND === :cpu && println("Backend    : CPU   (no GPU found, falling back)")
        !use_gpu                        && println("Backend    : CPU   ($(Threads.nthreads()) threads)")
        _voxelize_cpu(scene_fn, xs, ys, zs, nx, ny, nz)
    end
end

voxelize(scene_fn, bmin::Vec3, bmax::Vec3, res::Float64; kw...) =
    voxelize(scene_fn, bmin, bmax, Float32(res); kw...)

"""
    offset(grid, δ)

Offset a voxel SDF field by `δ` mm.

- `δ > 0` : expands the shape  (positive dilation)
- `δ < 0` : shrinks the shape  (negative erosion)

Returns a new grid; the input is not modified.

    grid, xs, ys, zs = voxelize(scene_fn, ...)
    thick = offset(grid, -1.5f0)   # 1.5 mm inward shell
"""
offset(grid::Array{Float32,3}, δ::Float32) = grid .- δ
offset(grid::Array{Float32,3}, δ::Real)    = offset(grid, Float32(δ))

# ─────────────────────────────────────────────────────────────
# BACKENDS
# ─────────────────────────────────────────────────────────────

function _voxelize_cpu(scene_fn, xs, ys, zs, nx, ny, nz)
    resolution = length(xs) > 1 ? xs[2] - xs[1] : 1f0

    # ── Narrow-band double-pass ────────────────────────────────────────────────
    # Pass 1 : coarse grid (stride F) → mark F³ blocks near the surface.
    # Pass 2 : fine evaluation only for marked voxels.
    # Sentinel for inactive voxels = coarse SDF value (correct sign, large |d|;
    # Marching Cubes ignores same-sign blocks far from zero).
    #
    # Safety band = 2 × block diagonal to handle non-Lipschitz-1 SDFs
    # (sdf_smooth_union, sdf_pipe).  Reduce F to 2 for very thin features.
    F    = 4
    band = Float32(F) * resolution * Float32(sqrt(3.0)) * 2f0

    grid   = Array{Float32}(undef, nx, ny, nz)
    active = falses(nx, ny, nz)

    # ── Pass 1: coarse ─────────────────────────────────────────────────────────
    Threads.@threads for k in 1:F:nz
        for j in 1:F:ny, i in 1:F:nx
            d  = scene_fn(Vec3(xs[i], ys[j], zs[k]))
            i1 = min(i + F - 1, nx)
            j1 = min(j + F - 1, ny)
            k1 = min(k + F - 1, nz)
            if abs(d) <= band
                for kk in k:k1, jj in j:j1, ii in i:i1
                    @inbounds active[ii, jj, kk] = true
                end
            else
                for kk in k:k1, jj in j:j1, ii in i:i1
                    @inbounds grid[ii, jj, kk] = d   # sentinel
                end
            end
        end
    end

    # ── Pass 2: fine (active voxels only) ─────────────────────────────────────
    Threads.@threads for k in 1:nz
        for j in 1:ny, i in 1:nx
            @inbounds active[i, j, k] || continue
            @inbounds grid[i, j, k] = scene_fn(Vec3(xs[i], ys[j], zs[k]))
        end
    end

    pct = round(100.0 * count(active) / (nx * ny * nz), digits=1)
    println("Narrow-band    : $(pct)% of voxels evaluated (coarse ×$(F))")
    return grid, xs, ys, zs
end

if HAS_CUDA
    @eval begin
        function _voxelize_cuda(scene_fn, xs, ys, zs, nx, ny, nz)
            xs_d, ys_d, zs_d = CUDA.CuArray(xs), CUDA.CuArray(ys), CUDA.CuArray(zs)
            grid_d  = CUDA.CuArray{Float32}(undef, nx, ny, nz)
            n_total = Int32(nx * ny * nz)
            @cuda threads=256 blocks=cld(n_total, 256) voxelize_kernel_cuda!(
                grid_d, scene_fn, xs_d, ys_d, zs_d, Int32(nx), Int32(ny), Int32(nz))
            CUDA.synchronize()
            return Array(grid_d), xs, ys, zs
        end
    end
end

if HAS_METAL
    @eval begin
        function _voxelize_metal(scene_fn, xs, ys, zs, nx, ny, nz)
            xs_d, ys_d, zs_d = MtlArray(xs), MtlArray(ys), MtlArray(zs)
            grid_d  = MtlArray{Float32}(undef, nx, ny, nz)
            n_total = Int32(nx * ny * nz)
            @metal threads=256 groups=cld(n_total, 256) voxelize_kernel_metal!(
                grid_d, scene_fn, xs_d, ys_d, zs_d, Int32(nx), Int32(ny), Int32(nz))
            Metal.synchronize()
            return Array(grid_d), xs, ys, zs
        end
    end
end
