#!/usr/bin/env julia
# Generate a 2D axisymmetric 5-degree wedge OpenFOAM (rhoCentralFoam, k-omega SST)
# case for the 20 bar blunt cooled aerospike lip & outer LOX collector rim heat-flux study.
#
# Exact 20 bar master geometry from GaSdf.size_aerospike_engine(AerospikeSpec()):
#   - C¹ circular spike throat arc (R_f = 4.0 mm) via GaSdf._aerospike_spike_r
#   - Angelino-tilted inner cowl via GaSdf._aerospike_cowl_in_r
#   - Blunt cooled lip vertical skirt (r = R_e = 95.58 mm, z ∈ [-5.5, 0] mm) -> cowlLipInnerWall
#   - Blunt lip nose underside (z = -5.5 mm, r ∈ [R_e, R_e + 4 mm])         -> cowlLipNoseWall
#   - Outer LOX collector rim underside (z = -5.5 mm, r ∈ [R_e+4, R_col_out]) -> cowlCollectorRimWall
#   - Outer collector housing (R_col_out = 118.94 mm) + 47° LPBF cone to R_cowl_out -> cowlOuterWall
#
# Usage:
#   julia --project=. validation/openfoam/aerospike_rim/gen_case.jl \
#       --dir output/openfoam/aerospike_rim/sl_coarse \
#       --p-amb 101325 --mesh coarse --t-wall 450 --end-time 0.002

using GaSdf, Printf

function parse_cli(args)
    opts = Dict{String,String}(
        "dir"      => "output/openfoam/aerospike_rim/sl_coarse",
        "p-amb"    => "101325.0",
        "mesh"     => "coarse",
        "t-wall"   => "450.0",     # "adiabatic" or numeric K (lip/rim/cowl/spike isothermal wall)
        "t-rim"    => "",          # optional override T_wall [K] on cowlLipNoseWall & cowlCollectorRimWall
        "end-time" => "0.002",
        "gas"      => "master",    # "master" | "cantera"
        "np"       => "4",
        "max-co"   => "0.25",
        "r-far"    => "0.40",
        "write-dt" => "0.0005",
    )
    i = 1
    while i <= length(args)
        k = args[i]
        startswith(k, "--") || error("unexpected argument: $k")
        key = k[3:end]
        haskey(opts, key) || error("unknown option --$key")
        i < length(args) || error("missing value for --$key")
        opts[key] = args[i + 1]
        i += 2
    end
    opts
end

const OPTS      = parse_cli(ARGS)
const CASE_DIR  = OPTS["dir"]
const P_AMB     = parse(Float64, OPTS["p-amb"])
const MESH_LVL  = Symbol(OPTS["mesh"])
const ADIABATIC = lowercase(OPTS["t-wall"]) == "adiabatic"
const T_WALL    = ADIABATIC ? NaN : parse(Float64, OPTS["t-wall"])
const T_RIM     = isempty(OPTS["t-rim"]) ? T_WALL : parse(Float64, OPTS["t-rim"])
const END_TIME  = parse(Float64, OPTS["end-time"])
const GAS_MODE  = Symbol(OPTS["gas"])
const NP        = parse(Int, OPTS["np"])
const MAX_CO    = parse(Float64, OPTS["max-co"])
const R_FAR_OPT = parse(Float64, OPTS["r-far"])
const WRITE_DT  = parse(Float64, OPTS["write-dt"])

MESH_LVL in (:coarse, :medium, :fine) || error("unknown --mesh $MESH_LVL (use coarse|medium|fine)")
GAS_MODE in (:master, :cantera) || error("unknown --gas $GAS_MODE (use master|cantera)")

spec = if GAS_MODE === :cantera
    kw = combustion_spec_kwargs(:methalox, 2.0e6, 3.2; inlet = :dual_regen, gamma_mode = :eq)
    AerospikeSpec(; kw...)
else
    AerospikeSpec()
end

a  = size_aerospike_engine(spec; verbose = false)
p  = a.spec
lg = GaSdf._aerospike_lip_geom(a, p)
cg = GaSdf._aerospike_lip_collector_geom(a, p)

# Exact 20 bar dimensions in meters
# OpenFOAM coordinates: X = -z_aerospike (exhaust flows in +X), Y = r >= 0, Z = ± r*tan(2.5 deg)
const R_e       = a.R_e_mm * 1e-3
const r_t_in    = a.r_throat_in_mm * 1e-3
const z_t_in    = a.z_throat_in_mm * 1e-3
const z_tip     = a.z_tip_mm * 1e-3
const r_base    = a.r_base_mm * 1e-3
const R_ch_in   = a.R_ch_in_mm * 1e-3
const R_ch_out  = a.R_ch_out_mm * 1e-3
const R_cowl_o  = a.R_cowl_out_mm * 1e-3
const z_face    = a.z_face_mm * 1e-3

const z_bot_m   = lg.z_bot * 1e-3              # -0.0055 m
const x_bot     = -z_bot_m                     # +0.0055 m (blunt lip & collector bottom plane)
const R_nose    = (a.R_e_mm + 4.0) * 1e-3      # 0.09958 m (boundary between lip_gas and rim_gas in 3D map)
const R_col_out = cg.R_col_out * 1e-3          # 0.11894 m (outer radius of LOX lip collector)
const z_col_top = (cg.z_col + cg.r_col + 0.5) * 1e-3  # +0.0079 m
const α_v       = tand(47.0)
const dh_col_ch = max(R_col_out - R_cowl_o, 0.0005) * α_v
const z_cone_hi = z_col_top + dh_col_ch        # ~ +0.0169 m

const x_face    = -z_face                      # -0.1108 m
const x_t_in    = -z_t_in                      # -0.00375 m
const x_tip     = -z_tip                       # +0.1259 m
const x_ext_up  = -0.070                       # upstream ambient extent (well above collector cone)
const X_far     = 0.460                        # downstream farfield (~3.7 × L_spike)
const R_far     = R_FAR_OPT                    # radial farfield (0.40 m standard, 0.58 m for 2 kPa)

# Exact spike & cowl inner contours from GaSdf (includes C¹ R_f = 4 mm throat fillet!)
eval_spike_r_m(x::Float64) = Float64(GaSdf._aerospike_spike_r(a, clamp(-x * 1e3, a.z_tip_mm, a.z_face_mm))) * 1e-3
eval_cowl_in_r_m(x::Float64) = (-x * 1e3 <= 0.0) ? R_e : Float64(GaSdf._aerospike_cowl_in_r(a, -x * 1e3)) * 1e-3

# Exact outer collector + 47° cone + cylindrical cowl profile for X ∈ [x_ext_up, x_bot]
function eval_cowl_out_r_m(x::Float64)
    z = -x
    if z <= z_col_top
        return R_col_out
    elseif z <= z_cone_hi
        t = (z - z_col_top) / max(z_cone_hi - z_col_top, 1e-9)
        return R_col_out + t * (R_cowl_o - R_col_out)
    else
        return R_cowl_o
    end
end

const r_sp_0      = eval_spike_r_m(0.0)
const r_sp_bot    = eval_spike_r_m(x_bot)
const r_cw_tin    = eval_cowl_in_r_m(x_t_in)
const r_mid_tip   = R_e + 0.014
const r_nose_tip  = R_nose + 0.016
const r_out_tip   = R_col_out + 0.024

# Wedge half-angle (2.5 deg -> 5 deg total axisymmetric wedge)
const half_angle = deg2rad(2.5)
const tan_ha     = tan(half_angle)

pts = Tuple{Float64, Float64, Float64}[]
function add_pair!(x::Float64, r::Float64)
    if r == 0.0
        push!(pts, (x, 0.0, 0.0))
        idx = length(pts) - 1
        return (idx, idx)
    else
        z = r * tan_ha
        push!(pts, (x, r,  z)); i_f = length(pts) - 1
        push!(pts, (x, r, -z)); i_b = length(pts) - 1
        return (i_f, i_b)
    end
end

# 2D keypoints for the 13-block conformal mesh
v_in_bot  = add_pair!(x_face, R_ch_in);     v_in_top  = add_pair!(x_face, R_ch_out)
v_th_bot  = add_pair!(x_t_in, r_t_in);      v_th_top  = add_pair!(x_t_in, r_cw_tin)
v_0_sp    = add_pair!(0.0,    r_sp_0);      v_0_re    = add_pair!(0.0,    R_e)

v_eu_bot  = add_pair!(x_ext_up, eval_cowl_out_r_m(x_ext_up))
v_eu_top  = add_pair!(x_ext_up, R_far)

v_b_sp    = add_pair!(x_bot, r_sp_bot)
v_b_re    = add_pair!(x_bot, R_e)
v_b_nose  = add_pair!(x_bot, R_nose)
v_b_col   = add_pair!(x_bot, R_col_out)
v_b_far   = add_pair!(x_bot, R_far)

v_t_ax    = add_pair!(x_tip, 0.0)
v_t_bs    = add_pair!(x_tip, r_base)
v_t_mid   = add_pair!(x_tip, r_mid_tip)
v_t_nose  = add_pair!(x_tip, r_nose_tip)
v_t_out   = add_pair!(x_tip, r_out_tip)
v_t_far   = add_pair!(x_tip, R_far)

v_f_ax    = add_pair!(X_far, 0.0)
v_f_bs    = add_pair!(X_far, r_base)
v_f_mid   = add_pair!(X_far, r_mid_tip)
v_f_nose  = add_pair!(X_far, r_nose_tip)
v_f_out   = add_pair!(X_far, r_out_tip)
v_f_far   = add_pair!(X_far, R_far)

fmt_hex(bl, br, tr, tl, nx, ny, gx, gy) =
    @sprintf("    hex (%d %d %d %d %d %d %d %d) (%d %d 1) simpleGrading (%s %s 1)\n",
             bl[2], br[2], tr[2], tl[2], bl[1], br[1], tr[1], tl[1], nx, ny, gx, gy)

face_left(bl, tl)        = @sprintf("            (%d %d %d %d)\n", bl[2], bl[1], tl[1], tl[2])
face_right(br, tr)       = @sprintf("            (%d %d %d %d)\n", br[2], tr[2], tr[1], br[1])
face_bottom(bl, br)      = @sprintf("            (%d %d %d %d)\n", bl[2], br[2], br[1], bl[1])
face_top(tl, tr)         = @sprintf("            (%d %d %d %d)\n", tl[2], tl[1], tr[1], tr[2])
face_front(bl,br,tr,tl)  = @sprintf("            (%d %d %d %d)\n", bl[1], br[1], tr[1], tl[1])
face_back(bl,br,tr,tl)   = @sprintf("            (%d %d %d %d)\n", bl[2], tl[2], tr[2], br[2])

function fmt_polyline_pair(v0, v1, xs_pts, r_fn)
    io = IOBuffer()
    for (side, sgn) in ((1, +1.0), (2, -1.0))
        println(io, "    polyLine $(v0[side]) $(v1[side]) (")
        for x in xs_pts
            r = r_fn(x)
            @printf(io, "        (%.12f %.12f %.12f)\n", x, r, sgn * r * tan_ha)
        end
        println(io, "    )")
    end
    String(take!(io))
end

for d in ("0", "constant", "system")
    mkpath(joinpath(CASE_DIR, d))
end

# ─── 1. system/blockMeshDict (13-block structured wedge with wall-normal clustering) ──
# Wall-normal clustering uses dual-sided expansion in the channel so both spikeWall & cowlWall
# resolve the boundary layer, and axial clustering toward x_bot (5.5 mm) resolves the rim face!
if MESH_LVL === :coarse
    nx_ch, nx_th, nx_sk, nx_eu, nx_sp, nx_wake = 32, 8, 10, 18, 52, 38
    ny_ch, ny_nose, ny_rim, ny_base            = 16, 8, 14, 12
    ny_far = R_far > 0.50 ? 22 : 16
    gx_sp, gx_eu, gx_wk, gy_far = "6", "0.25", "3.5", (R_far > 0.50 ? "16" : "12")
    gy_ch = "((0.5 0.5 2) (0.5 0.5 0.5))"
elseif MESH_LVL === :medium
    nx_ch, nx_th, nx_sk, nx_eu, nx_sp, nx_wake = 48, 14, 18, 28, 88, 52
    ny_ch, ny_nose, ny_rim, ny_base            = 28, 12, 22, 16
    ny_far = R_far > 0.50 ? 28 : 22
    gx_sp, gx_eu, gx_wk, gy_far = "12", "0.18", "3.5", (R_far > 0.50 ? "20" : "16")
    gy_ch = "((0.5 0.5 3.5) (0.5 0.5 0.285714))"
else # :fine
    nx_ch, nx_th, nx_sk, nx_eu, nx_sp, nx_wake = 64, 20, 26, 40, 140, 68
    ny_ch, ny_nose, ny_rim, ny_base            = 52, 20, 34, 24
    ny_far = R_far > 0.50 ? 36 : 30
    gx_sp, gx_eu, gx_wk, gy_far = "25", "0.10", "3.5", (R_far > 0.50 ? "24" : "20")
    gy_ch = "((0.5 0.5 8) (0.5 0.5 0.125))"
end

blocks_def = [
    (v_in_bot, v_th_bot, v_th_top, v_in_top, nx_ch,   ny_ch,   "0.25", gy_ch),  # 0a: chamber+convergent
    (v_th_bot, v_0_sp,   v_0_re,   v_th_top, nx_th,   ny_ch,   "1",    gy_ch),  # 0b: sonic throat
    (v_0_sp,   v_b_sp,   v_b_re,   v_0_re,   nx_sk,   ny_ch,   "1",    gy_ch),  # 0c: blunt lip inner skirt (5.5 mm)
    (v_eu_bot, v_b_col,  v_b_far,  v_eu_top, nx_eu,   ny_far,  gx_eu,  gy_far), # 1:  upstream ambient over collector
    (v_b_sp,   v_t_bs,   v_t_mid,  v_b_re,   nx_sp,   ny_ch,   gx_sp,  gy_ch),  # 2:  spike supersonic plume
    (v_b_re,   v_t_mid,  v_t_nose, v_b_nose, nx_sp,   ny_nose, gx_sp,  "1"),    # 3a: blunt lip nose wake (4 mm)
    (v_b_nose, v_t_nose, v_t_out,  v_b_col,  nx_sp,   ny_rim,  gx_sp,  "1.5"),  # 3b: collector rim wake (19.4 mm)
    (v_b_col,  v_t_out,  v_t_far,  v_b_far,  nx_sp,   ny_far,  gx_sp,  gy_far), # 4:  outer ambient
    (v_t_ax,   v_f_ax,   v_f_bs,   v_t_bs,   nx_wake, ny_base, gx_wk,  "0.7"),  # 5:  spike base wake
    (v_t_bs,   v_f_bs,   v_f_mid,  v_t_mid,  nx_wake, ny_ch,   gx_wk,  gy_ch),  # 6:  plume core downstream
    (v_t_mid,  v_f_mid,  v_f_nose, v_t_nose, nx_wake, ny_nose, gx_wk,  "1"),    # 7a: lip shear downstream
    (v_t_nose, v_f_nose, v_f_out,  v_t_out,  nx_wake, ny_rim,  gx_wk,  "1.5"),  # 7b: rim shear downstream
    (v_t_out,  v_f_out,  v_f_far,  v_t_far,  nx_wake, ny_far,  gx_wk,  gy_far), # 8:  farfield downstream
]
n_cells_est = sum(b[5] * b[6] for b in blocks_def)

io = IOBuffer()
println(io, """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      blockMeshDict;
}
scale 1.0;

vertices
(""")
for (x, y, z) in pts
    @printf(io, "    (%.12f %.12f %.12f)\n", x, y, z)
end
println(io, ");\n\nblocks\n(")
for b in blocks_def
    print(io, fmt_hex(b...))
end
println(io, ");\n\nedges\n(")
print(io, fmt_polyline_pair(v_in_bot, v_th_bot, collect(range(x_face, x_t_in; length=80))[2:end-1], eval_spike_r_m))
print(io, fmt_polyline_pair(v_th_bot, v_0_sp,   collect(range(x_t_in, 0.0;    length=30))[2:end-1], eval_spike_r_m))
print(io, fmt_polyline_pair(v_0_sp,   v_b_sp,   collect(range(0.0,    x_bot;  length=25))[2:end-1], eval_spike_r_m))
print(io, fmt_polyline_pair(v_b_sp,   v_t_bs,   collect(range(x_bot,  x_tip;  length=120))[2:end-1], eval_spike_r_m))
print(io, fmt_polyline_pair(v_in_top, v_th_top, collect(range(x_face, x_t_in; length=80))[2:end-1], eval_cowl_in_r_m))
print(io, fmt_polyline_pair(v_th_top, v_0_re,   collect(range(x_t_in, 0.0;    length=30))[2:end-1], eval_cowl_in_r_m))
print(io, fmt_polyline_pair(v_eu_bot, v_b_col,  collect(range(x_ext_up, x_bot; length=80))[2:end-1], eval_cowl_out_r_m))
println(io, ");\n\nboundary\n(")

println(io, "    inlet\n    {\n        type patch;\n        faces\n        (")
print(io, face_left(v_in_bot, v_in_top))
println(io, "        );\n    }")

println(io, "    spikeWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_bottom(v_in_bot, v_th_bot))
print(io, face_bottom(v_th_bot, v_0_sp))
print(io, face_bottom(v_0_sp,   v_b_sp))
print(io, face_bottom(v_b_sp,   v_t_bs))
println(io, "        );\n    }")

println(io, "    spikeBaseWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_left(v_t_ax, v_t_bs))
println(io, "        );\n    }")

println(io, "    cowlWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_top(v_in_top, v_th_top))
print(io, face_top(v_th_top, v_0_re))
println(io, "        );\n    }")

println(io, "    cowlLipInnerWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_top(v_0_re, v_b_re))
println(io, "        );\n    }")

println(io, "    cowlLipNoseWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_left(v_b_re, v_b_nose))
println(io, "        );\n    }")

println(io, "    cowlCollectorRimWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_left(v_b_nose, v_b_col))
println(io, "        );\n    }")

println(io, "    cowlOuterWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_bottom(v_eu_bot, v_b_col))
println(io, "        );\n    }")

println(io, "    farfield\n    {\n        type patch;\n        faces\n        (")
print(io, face_left(v_eu_bot, v_eu_top))
print(io, face_top(v_eu_top, v_b_far))
print(io, face_top(v_b_far,  v_t_far))
print(io, face_top(v_t_far,  v_f_far))
println(io, "        );\n    }")

println(io, "    outlet\n    {\n        type patch;\n        faces\n        (")
print(io, face_right(v_f_ax,   v_f_bs))
print(io, face_right(v_f_bs,   v_f_mid))
print(io, face_right(v_f_mid,  v_f_nose))
print(io, face_right(v_f_nose, v_f_out))
print(io, face_right(v_f_out,  v_f_far))
println(io, "        );\n    }")

println(io, "    axis\n    {\n        type empty;\n        faces\n        (")
print(io, face_bottom(v_t_ax, v_f_ax))
println(io, "        );\n    }")

println(io, "    wedgeFront\n    {\n        type wedge;\n        faces\n        (")
for b in blocks_def; print(io, face_front(b[1], b[2], b[3], b[4])); end
println(io, "        );\n    }")

println(io, "    wedgeBack\n    {\n        type wedge;\n        faces\n        (")
for b in blocks_def; print(io, face_back(b[1], b[2], b[3], b[4])); end
println(io, "        );\n    }")

println(io, ");\n\nmergePatchPairs\n(\n);")
write(joinpath(CASE_DIR, "system", "blockMeshDict"), String(take!(io)))

# ─── 2. constant/thermophysicalProperties & turbulenceProperties ───
R_gas    = R_univ / p.M_mol
Cp_exact = p.γ_gas / (p.γ_gas - 1.0) * R_gas

write(joinpath(CASE_DIR, "constant", "thermophysicalProperties"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      thermophysicalProperties;
}
thermoType
{
    type            hePsiThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleInternalEnergy;
}
mixture
{
    specie      { molWeight $(p.M_mol * 1e3); }
    thermodynamics { Cp $(@sprintf("%.6f", Cp_exact)); Hf 0; }
    transport   { mu $(p.mu_g); Pr $(p.Pr_g); }
}
""")

write(joinpath(CASE_DIR, "constant", "turbulenceProperties"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      turbulenceProperties;
}
simulationType  RAS;
RAS
{
    RASModel        kOmegaSST;
    turbulence      on;
    printCoeffs     on;
}
""")

# ─── 3. Initial fields in 0/ ─────────────────────────────────
const ALL_WALLS = "(spikeWall|spikeBaseWall|cowlWall|cowlLipInnerWall|cowlLipNoseWall|cowlCollectorRimWall|cowlOuterWall)"
walls_bc(body) = """
    "$ALL_WALLS"
    {
$body
    }
    axis        { type empty; }
    wedgeFront  { type wedge; }
    wedgeBack   { type wedge; }
"""

write(joinpath(CASE_DIR, "0", "p"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      p;
}
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform $(P_AMB);
boundaryField
{
    inlet
    {
        type            totalPressure;
        p0              uniform $(p.p_c_Pa);
        gamma           $(p.γ_gas);
        value           uniform $(p.p_c_Pa * 0.995);
    }
    farfield
    {
        type            totalPressure;
        p0              uniform $(P_AMB);
        gamma           $(p.γ_gas);
        value           uniform $(P_AMB);
    }
    outlet
    {
        type            waveTransmissive;
        field           p;
        phi             phi;
        rho             rho;
        psi             thermo:psi;
        gamma           $(p.γ_gas);
        fieldInf        $(P_AMB);
        lInf            0.05;
        value           uniform $(P_AMB);
    }
$(walls_bc("        type            zeroGradient;"))
}
""")

t_walls_block = if ADIABATIC
    walls_bc("        type            zeroGradient;")
else
    """
    "(spikeWall|spikeBaseWall|cowlWall|cowlLipInnerWall)"
    {
        type            fixedValue;
        value           uniform $(T_WALL);
    }
    "(cowlLipNoseWall|cowlCollectorRimWall|cowlOuterWall)"
    {
        type            fixedValue;
        value           uniform $(T_RIM);
    }
    axis        { type empty; }
    wedgeFront  { type wedge; }
    wedgeBack   { type wedge; }
"""
end

write(joinpath(CASE_DIR, "0", "T"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      T;
}
dimensions      [0 0 0 1 0 0 0];
internalField   uniform 300;
boundaryField
{
    inlet
    {
        type            totalTemperature;
        T0              uniform $(p.T_c_K);
        gamma           $(p.γ_gas);
        value           uniform $(p.T_c_K * 0.998);
    }
    farfield { type inletOutlet; inletValue uniform 300; value uniform 300; }
    outlet   { type inletOutlet; inletValue uniform 300; value uniform 300; }
$(t_walls_block)
}
""")

write(joinpath(CASE_DIR, "0", "U"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       volVectorField;
    object      U;
}
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    inlet    { type pressureInletOutletVelocity; value uniform (50 0 0); }
    farfield { type pressureInletOutletVelocity; value uniform (0 0 0); }
    outlet   { type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }
$(walls_bc("        type            noSlip;"))
}
""")

write(joinpath(CASE_DIR, "0", "k"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      k;
}
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 1.0;
boundaryField
{
    inlet    { type fixedValue; value uniform 50.0; }
    farfield { type inletOutlet; inletValue uniform 1.0; value uniform 1.0; }
    outlet   { type inletOutlet; inletValue uniform 1.0; value uniform 1.0; }
$(walls_bc("        type            kqRWallFunction;\n        value           uniform 1.0;"))
}
""")

write(joinpath(CASE_DIR, "0", "omega"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      omega;
}
dimensions      [0 0 -1 0 0 0 0];
internalField   uniform 500;
boundaryField
{
    inlet    { type fixedValue; value uniform 5000; }
    farfield { type inletOutlet; inletValue uniform 500; value uniform 500; }
    outlet   { type inletOutlet; inletValue uniform 500; value uniform 500; }
$(walls_bc("        type            omegaWallFunction;\n        value           uniform 500;"))
}
""")

write(joinpath(CASE_DIR, "0", "nut"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      nut;
}
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet    { type calculated; value uniform 0; }
    farfield { type calculated; value uniform 0; }
    outlet   { type calculated; value uniform 0; }
$(walls_bc("        type            nutkWallFunction;\n        value           uniform 0;"))
}
""")

write(joinpath(CASE_DIR, "0", "alphat"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      alphat;
}
dimensions      [1 -1 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet    { type calculated; value uniform 0; }
    farfield { type calculated; value uniform 0; }
    outlet   { type calculated; value uniform 0; }
$(walls_bc("        type            compressible::alphatJayatillekeWallFunction;\n        Prt             0.85;\n        value           uniform 0;"))
}
""")

# ─── 4. system/setFieldsDict (initialize chamber at Pc, Tc) ──
write(joinpath(CASE_DIR, "system", "setFieldsDict"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      setFieldsDict;
}
defaultFieldValues
(
    volScalarFieldValue p $(P_AMB)
    volScalarFieldValue T 300
    volVectorFieldValue U (0 0 0)
);
regions
(
    boxToCell
    {
        box (-0.20 0.0 -0.10) (-0.0005 $(R_ch_out + 0.002) 0.10);
        fieldValues
        (
            volScalarFieldValue p $(p.p_c_Pa)
            volScalarFieldValue T $(p.T_c_K)
            volVectorFieldValue U (100 0 0)
        );
    }
);
""")

# ─── 5. system/fvSchemes, fvSolution, decomposeParDict, controlDict ──
write(joinpath(CASE_DIR, "system", "fvSchemes"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvSchemes;
}
fluxScheme      Kurganov;
ddtSchemes      { default Euler; }
gradSchemes     { default cellLimited Gauss linear 1; }
divSchemes
{
    default         none;
    div(tauMC)      Gauss linear;
    div(phi,k)      Gauss upwind;
    div(phi,omega)  Gauss upwind;
    div(phi,e)      Gauss limitedLinear 1;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes
{
    default          linear;
    reconstruct(rho) Minmod;
    reconstruct(U)   MinmodV;
    reconstruct(T)   Minmod;
}
snGradSchemes   { default corrected; }
wallDist        { method meshWave; }
""")

write(joinpath(CASE_DIR, "system", "fvSolution"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvSolution;
}
solvers
{
    "(rho|rhoU|rhoE)" { solver diagonal; }
    U                 { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-9; relTol 0.01; }
    e                 { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-9; relTol 0.01; }
    "(k|omega)"       { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-7; relTol 0.01; }
}
""")

write(joinpath(CASE_DIR, "system", "decomposeParDict"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      decomposeParDict;
}
numberOfSubdomains $(NP);
method          scotch;
""")

write(joinpath(CASE_DIR, "system", "topoSetDict"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      topoSetDict;
}
actions
(
    {
        name    throatFaceSet;
        type    faceSet;
        action  new;
        source  boxToFace;
        box     (-0.00005 $(r_sp_0 - 0.001) -0.02) (0.00005 $(R_e + 0.0005) 0.02);
    }
    {
        name    throatFaces;
        type    faceZoneSet;
        action  new;
        source  setToFaceZone;
        faceSet throatFaceSet;
    }
);
""")

write_interval = min(WRITE_DT, END_TIME / 2.0)

write(joinpath(CASE_DIR, "system", "controlDict"), """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      controlDict;
}
application     rhoCentralFoam;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         $(END_TIME);
deltaT          1e-8;
writeControl    adjustableRunTime;
writeInterval   $(write_interval);
purgeWrite      0;
writeFormat     ascii;
writePrecision  7;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable yes;
adjustTimeStep  yes;
maxCo           $(MAX_CO);
maxDeltaT       5e-6;

functions
{
    MachNo
    {
        type            MachNo;
        libs            (fieldFunctionObjects);
        writeControl    writeTime;
    }
    wallHeatFlux
    {
        type            wallHeatFlux;
        libs            (fieldFunctionObjects);
        executeControl  timeStep;
        executeInterval 200;
        writeControl    writeTime;
        log             false;
        patches         (cowlWall cowlLipInnerWall cowlLipNoseWall cowlCollectorRimWall cowlOuterWall spikeWall);
    }
    yPlus
    {
        type            yPlus;
        libs            (fieldFunctionObjects);
        writeControl    writeTime;
        log             false;
    }
    massFlowInlet
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   200;
        log             false;
        writeFields     false;
        regionType      patch;
        name            inlet;
        operation       sum;
        fields          (phi);
    }
    massFlowThroat
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   200;
        log             false;
        writeFields     false;
        regionType      faceZone;
        name            throatFaces;
        operation       sum;
        fields          (phi);
    }
    rimTempAvg
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   200;
        log             false;
        writeFields     false;
        regionType      patch;
        name            cowlCollectorRimWall;
        operation       areaAverage;
        fields          (T p);
    }
    noseTempAvg
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   200;
        log             false;
        writeFields     false;
        regionType      patch;
        name            cowlLipNoseWall;
        operation       areaAverage;
        fields          (T p);
    }
    lipInnerTempAvg
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   200;
        log             false;
        writeFields     false;
        regionType      patch;
        name            cowlLipInnerWall;
        operation       areaAverage;
        fields          (T p);
    }
    rimProbes
    {
        type            probes;
        libs            (sampling);
        writeControl    timeStep;
        writeInterval   200;
        fields          (T p U);
        probeLocations
        (
            ($(x_bot + 0.002) $(R_e + 0.002) 0)
            ($(x_bot + 0.002) $(R_nose + 0.003) 0)
            ($(x_bot + 0.002) $(0.5 * (R_nose + R_col_out)) 0)
            ($(x_bot + 0.002) $(R_col_out - 0.002) 0)
            ($(x_bot + 0.015) $(0.5 * (R_nose + R_col_out)) 0)
        );
    }
}
""")

# Also record exact GaSdf reference metadata next to the case for post-processing
c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
D_t    = 2.0 * a.throat_gap_mm * 1e-3
mach_s = GaSdf._aerospike_spike_mach(a, p)
area_c = GaSdf._aerospike_subsonic_area(a, false)
s0     = GaSdf._aerospike_gas_state(a, p, mach_s, area_c, 0.0, false)
T_ref_bartz = ADIABATIC ? 600.0 : T_WALL
h_bartz_0, Taw_bartz_0 = GaSdf._bartz_film(p, D_t, c_star, s0, T_ref_bartz)
q_bartz_0_MW = h_bartz_0 * (Taw_bartz_0 - T_ref_bartz) * 1e-6
h_bartz_rim, Taw_bartz_rim = GaSdf._bartz_film(p, D_t, c_star, s0, ADIABATIC ? 450.0 : T_RIM)
q_bartz_rim_MW = h_bartz_rim * (Taw_bartz_rim - (ADIABATIC ? 450.0 : T_RIM)) * 1e-6

open(joinpath(CASE_DIR, "case_meta.json"), "w") do f
    println(f, "{")
    @printf(f, "  \"gas_mode\": \"%s\",\n", string(GAS_MODE))
    @printf(f, "  \"mesh_level\": \"%s\",\n", string(MESH_LVL))
    @printf(f, "  \"n_cells_est\": %d,\n", n_cells_est)
    @printf(f, "  \"p_c_Pa\": %.2f,\n", p.p_c_Pa)
    @printf(f, "  \"T_c_K\": %.2f,\n", p.T_c_K)
    @printf(f, "  \"gamma\": %.5f,\n", p.γ_gas)
    @printf(f, "  \"M_mol\": %.6f,\n", p.M_mol)
    @printf(f, "  \"p_amb_Pa\": %.2f,\n", P_AMB)
    @printf(f, "  \"adiabatic\": %s,\n", ADIABATIC ? "true" : "false")
    @printf(f, "  \"T_wall_K\": %.2f,\n", ADIABATIC ? 0.0 : T_WALL)
    @printf(f, "  \"T_rim_K\": %.2f,\n", ADIABATIC ? 0.0 : T_RIM)
    @printf(f, "  \"end_time_s\": %.6g,\n", END_TIME)
    @printf(f, "  \"m_dot_1d_kg_s\": %.4f,\n", a.m_dot_tot_kg_s)
    @printf(f, "  \"R_e_mm\": %.4f,\n", a.R_e_mm)
    @printf(f, "  \"R_nose_mm\": %.4f,\n", R_nose * 1e3)
    @printf(f, "  \"R_col_out_mm\": %.4f,\n", R_col_out * 1e3)
    @printf(f, "  \"z_bot_mm\": %.4f,\n", lg.z_bot)
    @printf(f, "  \"bartz_lip_T_wall_K\": %.2f,\n", T_ref_bartz)
    @printf(f, "  \"bartz_lip_h_W_m2K\": %.2f,\n", h_bartz_0)
    @printf(f, "  \"bartz_lip_Taw_K\": %.2f,\n", Taw_bartz_0)
    @printf(f, "  \"bartz_lip_q_MW_m2\": %.4f,\n", q_bartz_0_MW)
    @printf(f, "  \"bartz_rim_T_wall_K\": %.2f,\n", ADIABATIC ? 450.0 : T_RIM)
    @printf(f, "  \"bartz_rim_q_MW_m2\": %.4f\n", q_bartz_rim_MW)
    println(f, "}")
end

@printf("Generated rim-plume OpenFOAM case [%s] mesh=%s (~%d cells) P_amb=%.1f Pa T_wall=%s gas=%s\n",
        CASE_DIR, MESH_LVL, n_cells_est, P_AMB, ADIABATIC ? "adiabatic" : "$(T_WALL)/$(T_RIM)K", GAS_MODE)
