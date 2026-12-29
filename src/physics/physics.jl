# ============================================================
#  physics.jl — Physics sub-library loader
#
#  Include this file to get all physics utilities:
#    FluidProps, FLUIDS, fluid()
#    pipe_sizing, reynolds, dittus_boelter, gnielinski, …
#    coil_heat_transfer
#    prandtl_meyer, mach_from_area_ratio, nozzle_size
#    R_univ, g0, σ_SB
#
#  Usage:
#    include(joinpath(@__DIR__, "..", "src", "physics", "physics.jl"))
# ============================================================

include(joinpath(@__DIR__, "constants.jl"))
include(joinpath(@__DIR__, "fluid_properties.jl"))
include(joinpath(@__DIR__, "cryo_props.jl"))
include(joinpath(@__DIR__, "copper_alloys.jl"))
include(joinpath(@__DIR__, "combustion.jl"))
include(joinpath(@__DIR__, "turbulent_flow.jl"))
include(joinpath(@__DIR__, "curved_duct.jl"))
include(joinpath(@__DIR__, "compressible_flow.jl"))
