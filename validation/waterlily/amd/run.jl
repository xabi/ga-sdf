using AMDGPU
AMDGPU.functional() || error("No working AMD GPU found")
include("../benchmark.jl")

@show AMDGPU.devices()
n = parse(Int,get(ENV,"HX_GRID","80"))
sides = isempty(ARGS) ? (:hot,:cold) : Symbol.(ARGS)
for side in sides
    r = benchmark(side; n, mem=ROCArray, dir=joinpath(OUT,"amd"),
                  synchronize=AMDGPU.synchronize)
    @show r
    flush(stdout)
end
