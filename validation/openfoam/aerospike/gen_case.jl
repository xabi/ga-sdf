#!/usr/bin/env julia
# Generate a 2D axisymmetric 5-degree wedge OpenFOAM (rhoCentralFoam, k-omega SST)
# case directly from GaSdf.size_aerospike_engine().
#
# Usage:
#   julia --project=. validation/openfoam/aerospike/gen_case.jl [case_dir] [mode] [p_amb_Pa]
#
# Modes:
#   fixed_code       (default) Exact cowl & spike geometry from current src/models/aerospike_engine.jl
#   tilted_cowl                Prototype wider chamber (R_ch_out = R_e + 16 mm) with Angelino-tilted cowl
#   as_built_legacy            Historical pre-fix cosine cowl (pinched throat 1.46 mm = 37% A_t; alias: as_built)

using GaSdf, Printf

const CASE_DIR = length(ARGS) >= 1 ? ARGS[1] : "output/openfoam/aerospike/case_fixed_code_design"
const RAW_MODE = length(ARGS) >= 2 ? Symbol(ARGS[2]) : :fixed_code
const MODE     = RAW_MODE == :as_built ? :as_built_legacy : RAW_MODE
const P_AMB    = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 37611.8

MODE in (:fixed_code, :tilted_cowl, :as_built_legacy) ||
    error("Unknown mode '$RAW_MODE'. Expected: fixed_code | tilted_cowl | as_built_legacy")

a = size_aerospike_engine(AerospikeSpec(); verbose=false)
p = a.spec

const R_e      = a.R_e_mm * 1e-3
const r_t_in   = a.r_throat_in_mm * 1e-3
const z_t_in   = a.z_throat_in_mm * 1e-3
const z_tip    = a.z_tip_mm * 1e-3
const r_base   = a.r_base_mm * 1e-3
const R_ch_in  = a.R_ch_in_mm * 1e-3
const L_conv   = a.L_conv_mm * 1e-3
const z_face   = a.z_face_mm * 1e-3
const t_cowl   = (a.R_cowl_out_mm - a.R_ch_out_mm) * 1e-3

const R_ch_out = if MODE == :tilted_cowl
    R_e + 0.016
elseif MODE == :as_built_legacy
    R_e + 0.0065  # Pre-fix chamber radius (84.537 mm) before Angelino-tilted cowl fix
else
    a.R_ch_out_mm * 1e-3
end
const R_cowl_o = R_ch_out + t_cowl

# Coordinate mapping: OpenFOAM X = -z_aerospike (exhaust flows in +X), Y = r >= 0, Z = +/- r*tan(2.5 deg)
const x_face   = -z_face
const x_t_in   = -z_t_in
const x_tip    = -z_tip
const x_ext_up = -0.060  # upstream extent of outer ambient domain
const X_far    = 0.420   # downstream extent of plume domain (~4.1 x L_spike_trunc)
const R_far    = 0.340   # radial farfield extent (~4.4 x R_e)

# Inner spike contour r_spike(x) for x in [x_face, x_tip] (z = -x)
function eval_spike_r_m(x::Float64)
    z_mm = -x * 1e3
    if z_mm <= a.z_throat_in_mm
        zc = clamp(z_mm, a.z_tip_mm, a.z_throat_in_mm)
        u  = (zc - a.z_tip_mm) / max(a.z_throat_in_mm - a.z_tip_mm, 1e-6) * (length(a.spike_zs) - 1) + 1.0
        i  = clamp(floor(Int, u), 1, length(a.spike_zs) - 1)
        t  = u - i
        return (a.spike_rs[i] * (1.0 - t) + a.spike_rs[i + 1] * t) * 1e-3
    else
        z_hi = a.z_throat_in_mm + a.L_conv_mm
        if z_mm >= z_hi
            return R_ch_in
        else
            u = (z_mm - a.z_throat_in_mm) / a.L_conv_mm
            return (a.r_throat_in_mm + 0.5 * (a.R_ch_in_mm - a.r_throat_in_mm) * (1.0 - cos(π * u))) * 1e-3
        end
    end
end

# Inner cowl contour r_cowl_in(x) for x in [x_face, 0] (z = -x >= 0)
const ν_e     = deg2rad(a.ν_exit_deg)
const m0_cowl = tan(ν_e)
function eval_cowl_in_r_m(x::Float64)
    z_mm = -x * 1e3
    z_mm <= 0.0 && return R_e
    if MODE == :fixed_code
        return GaSdf._aerospike_cowl_in_r(a, z_mm) * 1e-3
    elseif MODE == :tilted_cowl
        z1_mm = 14.0
        Δr_mm = (R_ch_out - R_e) * 1e3
        z_mm >= z1_mm && return R_ch_out
        z_p = Δr_mm / m0_cowl
        A = z1_mm - 2.0 * z_p
        B = 2.0 * z_p
        C = -z_mm
        t = abs(A) < 1e-9 ? z_mm / B : (-B + sqrt(max(B^2 - 4.0 * A * C, 0.0))) / (2.0 * A)
        return R_e + (Δr_mm * 1e-3) * (2.0 * t - t^2)
    else
        # Pre-fix cosine cowl (reproduces the 1.46 mm = 37.2% A_t upstream throat pinch)
        z_conv_hi = a.z_throat_in_mm + a.L_conv_mm
        if z_mm >= z_conv_hi
            return R_ch_out
        else
            u = z_mm / z_conv_hi
            return R_e + 0.5 * (R_ch_out - R_e) * (1.0 - cos(π * u))
        end
    end
end

const r_sp_0      = eval_spike_r_m(0.0)
const r_cw_tin    = eval_cowl_in_r_m(x_t_in)
const r_mid_tip   = R_e + 0.012
const r_outer_tip = R_cowl_o + 0.020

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

# 2D grid of keypoints (front +z, back -z)
v_in_bot = add_pair!(x_face, R_ch_in);   v_in_top = add_pair!(x_face, R_ch_out)
v_th_bot = add_pair!(x_t_in, r_t_in);    v_th_top = add_pair!(x_t_in, r_cw_tin)
v_eu_bot = add_pair!(x_ext_up, R_cowl_o); v_eu_top = add_pair!(x_ext_up, R_far)
v_0_sp   = add_pair!(0.0, r_sp_0);       v_0_re   = add_pair!(0.0, R_e)
v_0_co   = add_pair!(0.0, R_cowl_o);     v_0_far  = add_pair!(0.0, R_far)
v_t_ax   = add_pair!(x_tip, 0.0);        v_t_bs   = add_pair!(x_tip, r_base)
v_t_mid  = add_pair!(x_tip, r_mid_tip);  v_t_out  = add_pair!(x_tip, r_outer_tip)
v_t_far  = add_pair!(x_tip, R_far)
v_f_ax   = add_pair!(X_far, 0.0);        v_f_bs   = add_pair!(X_far, r_base)
v_f_mid  = add_pair!(X_far, r_mid_tip);  v_f_out  = add_pair!(X_far, r_outer_tip)
v_f_far  = add_pair!(X_far, R_far)

fmt_hex(bl, br, tr, tl, nx, ny, gx, gy) =
    @sprintf("    hex (%d %d %d %d %d %d %d %d) (%d %d 1) simpleGrading (%s %s 1)\n",
             bl[2], br[2], tr[2], tl[2], bl[1], br[1], tr[1], tl[1], nx, ny, gx, gy)

face_left(bl, tl)        = @sprintf("            (%d %d %d %d)\n", bl[2], bl[1], tl[1], tl[2])
face_right(br, tr)       = @sprintf("            (%d %d %d %d)\n", br[2], tr[2], tr[1], br[1])
face_bottom(bl, br)      = @sprintf("            (%d %d %d %d)\n", bl[2], br[2], br[1], bl[1])
face_top(tl, tr)         = @sprintf("            (%d %d %d %d)\n", tl[2], tl[1], tr[1], tr[2])
face_front(bl,br,tr,tl)  = @sprintf("            (%d %d %d %d)\n", bl[1], br[1], tr[1], tl[1])
face_back(bl,br,tr,tl)   = @sprintf("            (%d %d %d %d)\n", bl[2], tl[2], tr[2], br[2])

# PolyLine edges (zero spline overshoot at the sharp throat crown)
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

# ─── 1. system/blockMeshDict (10-block structured wedge, 4,804 cells) ──
nx_ch, nx_th, nx_eu, nx_sp, nx_wake = 32, 6, 12, 52, 46
ny_ch, ny_lip, ny_far, ny_base      = 14, 6, 16, 12
gy_ch, gx_sp                        = "1", "1.4"

blocks_def = [
    (v_in_bot, v_th_bot, v_th_top, v_in_top, nx_ch,   ny_ch,   "0.25", gy_ch), # 0a: chamber+convergent
    (v_th_bot, v_0_sp,   v_0_re,   v_th_top, nx_th,   ny_ch,   "1",    gy_ch), # 0b: sonic throat
    (v_eu_bot, v_0_co,   v_0_far,  v_eu_top, nx_eu,   ny_far,  "0.4",  "8"),   # 1: upstream ambient
    (v_0_sp,   v_t_bs,   v_t_mid,  v_0_re,   nx_sp,   ny_ch,   gx_sp,  gy_ch), # 2: spike expansion
    (v_0_re,   v_t_mid,  v_t_out,  v_0_co,   nx_sp,   ny_lip,  gx_sp,  "1"),   # 3: lip shear layer
    (v_0_co,   v_t_out,  v_t_far,  v_0_far,  nx_sp,   ny_far,  gx_sp,  "8"),   # 4: outer ambient
    (v_t_ax,   v_f_ax,   v_f_bs,   v_t_bs,   nx_wake, ny_base, "5",    "0.7"), # 5: base wake
    (v_t_bs,   v_f_bs,   v_f_mid,  v_t_mid,  nx_wake, ny_ch,   "5",    gy_ch), # 6: plume core
    (v_t_mid,  v_f_mid,  v_f_out,  v_t_out,  nx_wake, ny_lip,  "5",    "1"),   # 7: plume shear
    (v_t_out,  v_f_out,  v_f_far,  v_t_far,  nx_wake, ny_far,  "5",    "8"),   # 8: downstream ambient
]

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
print(io, fmt_polyline_pair(v_in_top, v_th_top, collect(range(x_face, x_t_in; length=80))[2:end-1], eval_cowl_in_r_m))
print(io, fmt_polyline_pair(v_th_top, v_0_re,   collect(range(x_t_in, 0.0;    length=30))[2:end-1], eval_cowl_in_r_m))
print(io, fmt_polyline_pair(v_0_sp,   v_t_bs,   collect(range(0.0,    x_tip;  length=120))[2:end-1], eval_spike_r_m))
println(io, ");\n\nboundary\n(")

println(io, "    inlet\n    {\n        type patch;\n        faces\n        (")
print(io, face_left(v_in_bot, v_in_top))
println(io, "        );\n    }")

println(io, "    spikeWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_bottom(v_in_bot, v_th_bot))
print(io, face_bottom(v_th_bot, v_0_sp))
print(io, face_bottom(v_0_sp,   v_t_bs))
println(io, "        );\n    }")

println(io, "    spikeBaseWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_left(v_t_ax, v_t_bs))
println(io, "        );\n    }")

println(io, "    cowlWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_top(v_in_top, v_th_top))
print(io, face_top(v_th_top, v_0_re))
println(io, "        );\n    }")

println(io, "    cowlLipWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_left(v_0_re, v_0_co))
println(io, "        );\n    }")

println(io, "    cowlOuterWall\n    {\n        type wall;\n        faces\n        (")
print(io, face_bottom(v_eu_bot, v_0_co))
println(io, "        );\n    }")

println(io, "    farfield\n    {\n        type patch;\n        faces\n        (")
print(io, face_left(v_eu_bot, v_eu_top))
print(io, face_top(v_eu_top, v_0_far))
print(io, face_top(v_0_far,  v_t_far))
print(io, face_top(v_t_far,  v_f_far))
println(io, "        );\n    }")

println(io, "    outlet\n    {\n        type patch;\n        faces\n        (")
print(io, face_right(v_f_ax,  v_f_bs))
print(io, face_right(v_f_bs,  v_f_mid))
print(io, face_right(v_f_mid, v_f_out))
print(io, face_right(v_f_out, v_f_far))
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
walls_bc(body) = """
    "(spikeWall|spikeBaseWall|cowlWall|cowlLipWall|cowlOuterWall)"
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
$(walls_bc("        type            zeroGradient;"))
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
$(walls_bc("        type            compressible::alphatWallFunction;\n        Prt             0.85;\n        value           uniform 0;"))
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
numberOfSubdomains 4;
method          scotch;
""")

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
endTime         0.00055;
deltaT          1e-8;
writeControl    adjustableRunTime;
writeInterval   0.000275;
purgeWrite      0;
writeFormat     ascii;
writePrecision  7;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable yes;
adjustTimeStep  yes;
maxCo           0.40;
maxDeltaT       5e-6;

functions
{
    MachNo
    {
        type            MachNo;
        libs            (fieldFunctionObjects);
        writeControl    writeTime;
    }
    massFlowInlet
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   50;
        log             false;
        writeFields     false;
        regionType      patch;
        name            inlet;
        operation       sum;
        fields          (phi);
    }
    pInletAvg
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   50;
        log             false;
        writeFields     false;
        regionType      patch;
        name            inlet;
        operation       areaAverage;
        fields          (p U rho);
    }
    pBaseAvg
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeInterval   50;
        log             false;
        writeFields     false;
        regionType      patch;
        name            spikeBaseWall;
        operation       areaAverage;
        fields          (p);
    }
    forcesSpike
    {
        type            forces;
        libs            (forces);
        writeControl    timeStep;
        writeInterval   50;
        log             false;
        patches         (spikeWall);
        rho             rho;
        pRef            $(P_AMB);
        CofR            (0 0 0);
    }
    forcesBase
    {
        type            forces;
        libs            (forces);
        writeControl    timeStep;
        writeInterval   50;
        log             false;
        patches         (spikeBaseWall);
        rho             rho;
        pRef            $(P_AMB);
        CofR            (0 0 0);
    }
    forcesCowl
    {
        type            forces;
        libs            (forces);
        writeControl    timeStep;
        writeInterval   50;
        log             false;
        patches         (cowlWall cowlLipWall);
        rho             rho;
        pRef            $(P_AMB);
        CofR            (0 0 0);
    }
}
""")

@printf("Generated OpenFOAM case [%s] mode=%s P_amb=%.1f Pa (R_ch_out=%.2f mm, r_sp_0=%.2f mm)\n",
        CASE_DIR, MODE, P_AMB, R_ch_out*1e3, r_sp_0*1e3)
