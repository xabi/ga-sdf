# ============================================================
#  gpu_backend.jl — GPU backend detection (CUDA / Metal / CPU)
#
#  Exposes :
#    HAS_CUDA     :: Bool
#    HAS_METAL    :: Bool
#    GPU_BACKEND  :: Symbol   (:cuda | :metal | :cpu)
#    gpu_info()
#
#  No dependencies. Safe to include multiple times (guards below).
# ============================================================

if !@isdefined(GPU_BACKEND)

const HAS_CUDA = try
    using CUDA
    CUDA.functional()
catch
    false
end

const HAS_METAL = try
    Sys.isapple() || error("Metal only on macOS")
    using Metal
    Metal.functional()
catch
    false
end

const GPU_BACKEND = HAS_CUDA ? :cuda : HAS_METAL ? :metal : :cpu

"""
    gpu_info()

Prints the detected GPU backend and device name.
"""
function gpu_info()
    if HAS_CUDA
        println("GPU backend : CUDA  — $(CUDA.name(CUDA.device()))")
    elseif HAS_METAL
        println("GPU backend : Metal — $(Metal.device().name)")
    else
        println("GPU backend : none  — CPU only ($(Threads.nthreads()) threads)")
    end
end

end # @isdefined guard
