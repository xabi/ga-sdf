# ============================================================
#  gpu_backend.jl — GPU backend info
#
#  Constants (HAS_CUDA, HAS_METAL, GPU_BACKEND) and conditional
#  `using CUDA/Metal` are in the module top-level (GaSdf.jl).
# ============================================================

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
