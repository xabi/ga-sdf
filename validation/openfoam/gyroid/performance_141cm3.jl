# Use the exact same operating point and whole-core model as the LBM and
# WaterLily comparisons. The OpenFOAM inputs below are per periodic cell.
include("../../lbm/unsteady/compare.jl")

function target(case, side, fraction)
    op = operating_point(side, 64)
    (; water, cell, Dh) = op
    pitch = op.pitch*1e-3
    flow = op.target*fraction
    speed = flow/(cell.porosity*pitch^2)
    (; case, side, pitch_m=pitch, porosity=cell.porosity, wet_m2=op.wet, Dh_m=Dh,
       rho_kg_m3=water.ρ, cp_J_kgK=water.cp, k_W_mK=water.k, nu_m2_s=water.μ/water.ρ,
       flow_m3_s=flow, Re=water.ρ*speed*Dh/water.μ,
       source_W=water.ρ*water.cp*flow*pitch)
end

function targets(io)
    rows = (target(:laminar,:hot,1/30), target(:hot,:hot,1), target(:cold,:cold,1))
    println(io,join(keys(first(rows)),','))
    foreach(row -> println(io,join(values(row),',')),rows)
end

function whole_core(dp_hot,dp_cold,h_hot,h_cold)
    all(x -> isfinite(x) && x > 0,(dp_hot,dp_cold,h_hot,h_cold)) ||
        throw(ArgumentError("positive cell drops and heat transfer coefficients required"))
    result(side,dp_Pa) = (; op=operating_point(side,64), flow=(; dp_Pa))
    performance(result(:hot,dp_hot),result(:cold,dp_cold),h_hot,h_cold)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS == ["--targets"]
        targets(stdout)
    else
        length(ARGS) == 4 || error("expected --targets or dp_hot_Pa dp_cold_Pa h_hot h_cold")
        row = whole_core(parse.(Float64,ARGS)...)
        println(join(keys(row),','))
        println(join(values(row),','))
    end
end
