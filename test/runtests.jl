using Test
using GaSdf

const FILES = [
    "pga_screw",
    "sparse_kernel",
    "sparse_fields",
    "3mf",
    "voxel_mesh",
    "voxel_pressure",
    "tetra_mesh",
    "thermal_transfer",
    "calculix_results",
    "calculix_modes",
    "calculix_cycles",
    "calculix_feedback",
    "dfm",
    "tpms_cell",
    "tpms_fields",
    "lbm",
    "lbm_transport",
    "gyroid_friction",
    "compact_hx",
    "compact_hx_feedback",
    "hx_friction_audit",
    "compact_hx_lbm",
    "dutkowski_2025",
    "copper_alloys",
    "combustion",
    "hot_gas_reference",
    "swirl_injector",
    "regen_nozzle",
    "rocket_engine",
    "centrifugal_pump",
    "propulsion_assembly",
    "aerospike_engine",
    "aerospike_cooling",
    "wall_conduction_2d",
    "solid_conduction_3d",
    "design_loop",
    "aerospike_throat_loop",
    "aerospike_throat_coupon",
]

# Everything by default. To run some files only, by part of their name ("=name" for an
# exact one); `scripts/test_impacted.jl` picks those touched by the current changes:
#   julia --project=. -e 'using Pkg; Pkg.test(test_args=["throat", "cooling"])'
chosen = isempty(ARGS) ? FILES : filter(f -> any(a -> startswith(a, "=") ? a[2:end] == f : occursin(a, f), ARGS), FILES)
isempty(chosen) && error("no test file matches $ARGS")
seconds = Dict{String,Float64}()

@testset "GaSdf Test Suite" begin
    for f in chosen
        local ts
        seconds[f] = @elapsed ts = @testset "$f" begin
            include("test_$f.jl")
        end
        haskey(ENV, "GASDF_TEST_RESULTS") && !Test.anynonpass(ts) &&
            open(io -> println(io, f), ENV["GASDF_TEST_RESULTS"], "a")
    end
end

println("\nSlowest test files:")
for (f, s) in first(sort!(collect(seconds); by=last, rev=true), 12)
    println(lpad(round(Int, s), 6), " s  ", f)
end
println(lpad(round(Int, sum(values(seconds))), 6), " s  total")
