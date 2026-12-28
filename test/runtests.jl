using Test
using GaSdf

@testset "GaSdf Test Suite" begin
    include("test_pga_screw.jl")
    include("test_sparse_kernel.jl")
    include("test_sparse_fields.jl")
    include("test_3mf.jl")
    include("test_dfm.jl")
    include("test_tpms_cell.jl")
    include("test_tpms_fields.jl")
    include("test_lbm.jl")
    include("test_lbm_transport.jl")
    include("test_gyroid_friction.jl")
    include("test_compact_hx.jl")
    include("test_compact_hx_feedback.jl")
    include("test_hx_friction_audit.jl")
    include("test_compact_hx_lbm.jl")
    include("test_dutkowski_2025.jl")
    include("test_swirl_injector.jl")
    include("test_regen_nozzle.jl")
    include("test_rocket_engine.jl")
    include("test_centrifugal_pump.jl")
    include("test_propulsion_assembly.jl")
    include("test_aerospike_engine.jl")
    include("test_aerospike_cooling.jl")
    include("test_wall_conduction_2d.jl")
    include("test_solid_conduction_3d.jl")
end
