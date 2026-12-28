# ============================================================
#  models/propulsion_assembly.jl — Complete 10 kN Methalox
#  Electric-Pump-Fed Rocket Propulsion System Assembly
# ============================================================
#
#  Showcases Projective Geometric Algebra (PGA) SE(3) Motors +
#  PicoGK-style SparseGrid + Lattice for multi-component engineering:
#
#    PropulsionAssemblySpec → size_propulsion_assembly(spec)
#                           → build_propulsion_assembly(sizing; resolution)
#                           → verify_propulsion_assembly(model)
#                           → export_propulsion_assembly(model)
#
#  Components unified in a single SparseGrid via PGA `Motor` frames:
#    1. Central Monolithic 10 kN Methalox `RocketEngine` (at Motor())
#       - Rao bell + helical regen channels + 7-element coaxial swirl injector
#    2. LOX Electric Centrifugal Pump (`-X` side, placed via `M_lox_pump::Motor`)
#       - Matched to exact engine LOX flow (2.43 kg/s @ 40 bar, 32k rpm)
#       - Finned brushless electric motor housing bolted to rear `-Z` flange
#    3. CH₄ Fuel Electric Centrifugal Pump (`+X` side, placed via `M_fuel_pump::Motor`)
#       - Matched to exact engine Fuel flow (0.76 kg/s @ 43 bar, 38k rpm)
#       - Rotated +90° around Z so discharge faces inward toward engine skirt
#       - Finned brushless electric motor housing bolted to rear `-Z` flange
#    4. Two 3D Curved Cryogenic Transfer Ducts (`route_se3_duct`)
#       - Tangent-exact C¹ Hermite centerlines + PGA `slerp_se3` intermediate
#         frames connecting:
#           (a) LOX pump tangential discharge → Engine axial `+Z` LOX dome inlet
#           (b) CH₄ pump tangential discharge → Engine radial `+X` skirt Fuel inlet
#    5. Triangulated `Lattice` Structural Mounting Truss
#       - Ties both pump/motor powerpacks rigidly to the engine's 12-bolt mount ring

# ─────────────────────────────────────────────────────────────
# 1. SPECIFICATION & SIZING TYPES
# ─────────────────────────────────────────────────────────────

"""
    PropulsionAssemblySpec(; kwargs...)

Top-level system specification for an electric-pump-fed Methalox rocket engine
powerpack (central regeneratively-cooled engine + LOX & CH₄ e-pumps + electric
motors + 3D PGA SE(3) transfer ducts + structural mounting truss).
"""
struct PropulsionAssemblySpec
    engine_spec       :: RocketEngineSpec
    p_tank_Pa         :: Float64    # propellant tank ullage pressure [Pa]
    dp_line_margin_Pa :: Float64    # transfer duct + valve ΔP allowance [Pa]
    rpm_lox_pump      :: Float64    # LOX e-pump brushless speed [rpm]
    rpm_fuel_pump     :: Float64    # CH₄ e-pump brushless speed [rpm]
    duct_wall_t_mm    :: Float64    # cryogenic transfer duct wall thickness [mm]
    burn_duration_s   :: Float64    # nominal burn time for battery energy budget [s]
    strut_radius_mm   :: Float64    # structural mounting truss beam radius [mm]
end

function PropulsionAssemblySpec(;
        engine_spec       = RocketEngineSpec(),
        p_tank_Pa         = 350_000.0,    # 3.5 bar tank ullage
        dp_line_margin_Pa = 450_000.0,    # 4.5 bar feed line + check valve margin
        rpm_lox_pump      = 32_000.0,
        rpm_fuel_pump     = 85_000.0,     # still not feasible (eye cavitation): needs a multi-stage pump, not drawn yet
        duct_wall_t_mm    = 3.0,
        burn_duration_s   = 150.0,
        strut_radius_mm   = 3.2)
    PropulsionAssemblySpec(
        engine_spec, Float64(p_tank_Pa), Float64(dp_line_margin_Pa),
        Float64(rpm_lox_pump), Float64(rpm_fuel_pump),
        Float64(duct_wall_t_mm), Float64(burn_duration_s), Float64(strut_radius_mm))
end

"""
    PropulsionAssemblySizing

Coupled propulsion, dual e-pump turbomachinery, brushless electric drive power,
and PGA SE(3) placement sizing produced by `size_propulsion_assembly(spec)`.
"""
struct PropulsionAssemblySizing
    spec              :: PropulsionAssemblySpec
    engine            :: RocketEngineSizing
    lox_pump          :: CentrifugalPumpSizing
    fuel_pump         :: CentrifugalPumpSizing
    # Brushless electric motor envelopes [mm]
    L_motor_lox_mm    :: Float64
    R_motor_lox_mm    :: Float64
    L_motor_fuel_mm   :: Float64
    R_motor_fuel_mm   :: Float64
    # System power & energy KPIs
    P_elec_total_kW   :: Float64
    battery_kWh       :: Float64
    # Exact PGA Motor placements for all sub-assemblies
    M_engine          :: Motor
    M_lox_pump        :: Motor
    M_fuel_pump       :: Motor
end

function Base.show(io::IO, a::PropulsionAssemblySizing)
    e = a.engine
    println(io, "PropulsionAssemblySizing — $(round(e.spec.thrust_N/1e3,digits=1)) kN Electric-Pump-Fed Methalox Powerpack")
    @printf(io, "  Engine     : Pc=%.1f bar  O/F=%.2f  Isp=%.0f s  ṁ=%.2f kg/s (LOX=%.2f, CH4=%.2f)\n",
            e.spec.p_c_Pa/1e5, e.spec.OF_ratio, e.nozzle.Isp_s,
            e.nozzle.m_dot_tot_kg_s, e.m_dot_ox_kg_s, e.m_dot_fuel_kg_s)
    @printf(io, "  LOX e-Pump : ΔP=%.1f bar @ %.0f rpm  Ø_tip=%.1f mm  P_elec=%.1f kW  pos=%s\n",
            a.lox_pump.spec.dp_Pa/1e5, a.lox_pump.spec.rpm, 2*a.lox_pump.R_tip_mm,
            a.lox_pump.P_elec_kW, string(round.(Tuple(motor_origin(a.M_lox_pump)), digits=1)))
    @printf(io, "  CH4 e-Pump : ΔP=%.1f bar @ %.0f rpm  Ø_tip=%.1f mm  P_elec=%.1f kW  pos=%s\n",
            a.fuel_pump.spec.dp_Pa/1e5, a.fuel_pump.spec.rpm, 2*a.fuel_pump.R_tip_mm,
            a.fuel_pump.P_elec_kW, string(round.(Tuple(motor_origin(a.M_fuel_pump)), digits=1)))
    @printf(io, "  Powerpack  : P_elec_total=%.1f kW  Battery(%.0fs)=%.2f kWh\n",
            a.P_elec_total_kW, a.spec.burn_duration_s, a.battery_kWh)
end

# ─────────────────────────────────────────────────────────────
# 2. COUPLED SYSTEM SIZING & PGA POSE COMPUTATION
# ─────────────────────────────────────────────────────────────

"""
    size_propulsion_assembly(spec::PropulsionAssemblySpec; verbose=true) → PropulsionAssemblySizing

Jointly size the monolithic rocket engine, the LOX e-pump, the CH₄ Fuel e-pump,
both electric brushless motors, and compute their exact collision-free PGA `Motor`
poses relative to the central engine frame.
"""
function size_propulsion_assembly(spec::PropulsionAssemblySpec; verbose::Bool = true)
    eng = size_rocket_engine(spec.engine_spec; verbose=false)
    gp  = _rocket_engine_geometry_params(eng)

    # Required pump pressure rises matched directly to engine chamber + injector + regen ΔP
    dp_lox  = max(eng.spec.p_c_Pa + eng.dp_ox_Pa + spec.dp_line_margin_Pa - spec.p_tank_Pa, 2.0e6)
    dp_fuel = max(eng.spec.p_c_Pa + eng.dp_fuel_total_Pa + spec.dp_line_margin_Pa - spec.p_tank_Pa, 2.0e6)

    lox_spec = CentrifugalPumpSpec(
        fluid      = eng.spec.fluid_ox,
        m_dot_kg_s = eng.m_dot_ox_kg_s,
        dp_Pa      = dp_lox,
        p_inlet_Pa = spec.p_tank_Pa,
        p_vapor_Pa = 101_325.0,
        rpm        = spec.rpm_lox_pump,
    )
    fuel_spec = CentrifugalPumpSpec(
        fluid      = eng.spec.fluid_fuel,
        m_dot_kg_s = eng.m_dot_fuel_kg_s,
        dp_Pa      = dp_fuel,
        p_inlet_Pa = spec.p_tank_Pa,
        p_vapor_Pa = 101_325.0,
        rpm        = spec.rpm_fuel_pump,
    )
    lox_pump  = size_centrifugal_pump(lox_spec;  verbose=false)
    fuel_pump = size_centrifugal_pump(fuel_spec; verbose=false)

    # Brushless motor can dimensions scaled with electrical power & flange diameter
    R_motor_lox  = 0.88 * lox_pump.R_motor_flange_mm
    L_motor_lox  = clamp(36.0 + 1.4 * lox_pump.P_elec_kW, 44.0, 66.0)
    R_motor_fuel = 0.88 * fuel_pump.R_motor_flange_mm
    L_motor_fuel = clamp(34.0 + 1.4 * fuel_pump.P_elec_kW, 40.0, 62.0)

    P_tot_kW    = lox_pump.P_elec_kW + fuel_pump.P_elec_kW
    battery_kWh = P_tot_kW * (spec.burn_duration_s / 3600.0)

    # ── PGA SE(3) Motor Placements ────────────────────────────────────────────
    # Engine sits at world identity.
    M_engine = Motor()

    # Symmetric high-mounted Rutherford-style e-pump layout (both pumps beside injector head,
    # motors hanging cleanly beside cylindrical chamber — short stiff truss struts & clear of hot bell!)
    x_sym = Float32(eng.R_mount_flange_mm +
                    max(lox_pump.R_motor_flange_mm, fuel_pump.R_motor_flange_mm) + 20.0)
    z_hi  = Float32(eng.z_face_mm + 12.0)

    # LOX e-Pump on `-X` upper side:
    #   - Identity rotation → +Z suction faces UP toward LOX tank, -Z motor hangs DOWN,
    #     +Y tangential discharge sits in y >= 0 (100% visible in y < 0 cutaway!)
    M_lox_pump = Motor(Vec3(-x_sym, 0f0, z_hi))

    # CH₄ Fuel e-Pump on `+X` upper side (symmetric with LOX pump!):
    #   - Rotated +65° around +Z via GA Rotor → +Z suction faces UP toward CH₄ tank,
    #     -Z motor hangs DOWN beside chamber, tangential discharge exits cleanly in y > 0
    #     and feeds a compact 3D downcomer duct along the chamber to the bottom skirt torus!
    R_fuel = make_rotor_from_axis(Vec3(0f0, 0f0, 1f0), Float32(deg2rad(65.0)))
    M_fuel_pump = Motor(R_fuel, Vec3(x_sym, 0f0, z_hi))

    sizing = PropulsionAssemblySizing(
        spec, eng, lox_pump, fuel_pump,
        L_motor_lox, R_motor_lox, L_motor_fuel, R_motor_fuel,
        P_tot_kW, battery_kWh,
        M_engine, M_lox_pump, M_fuel_pump)
    verbose && println(sizing)
    sizing
end

# ─────────────────────────────────────────────────────────────
# 3. PGA SE(3) CURVED CRYOGENIC DUCT ROUTER & MOTOR CANS
# ─────────────────────────────────────────────────────────────

"""
    route_se3_duct(port_a::PortFrame, port_b::PortFrame;
                   n_pts=48, lead_mm=6.0f0, tangent_scale=0.65f0,
                   overlap_mm=5.0f0) → NamedTuple

Generate a C¹ tangent-exact 3D curved transfer duct connecting `port_a` (flow
exits along `+ez_a`) to `port_b` (flow enters along `-ez_b`), along with PGA
`slerp_se3` geodesic frames at every station:
- `pts`        : Vector{Vec3} centerline points (including flange bore overlap)
- `rads`       : Vector{Float32} smooth tapered bore radius from `port_a` to `port_b`
- `se3_frames` : Vector{Motor} PGA SE(3) geodesic frames from `slerp_se3(M_a, M_b_in, u)`
"""
function route_se3_duct(port_a::PortFrame, port_b::PortFrame;
                        n_pts::Int = 48,
                        lead_mm::Real = 6.0f0,
                        tangent_scale::Real = 0.65f0,
                        overlap_mm::Real = 5.0f0)
    M_a    = port_a.motor
    # 180° flip around local X turns port_b's outward +Z into inward flow direction -Z
    M_flip = Motor(make_rotor_from_axis(Vec3(1f0, 0f0, 0f0), Float32(π)))
    M_b_in = port_b.motor * M_flip

    pa = motor_origin(M_a)
    pb = motor_origin(port_b.motor)
    ta = motor_zaxis(M_a)              # outward from port_a (+flow)
    tb = motor_zaxis(M_b_in)           # inward into port_b  (+flow = -ez_b)

    ld  = Float32(lead_mm)
    ov  = Float32(overlap_mm)
    p0  = pa + ld * ta                 # end of straight departure stub
    p1  = pb - ld * tb                 # start of straight arrival stub (outside port_b!)
    dist = norm(p1 - p0)
    T0   = Float32(tangent_scale) * dist * ta
    T1   = Float32(tangent_scale) * dist * tb

    pts        = Vec3[]
    rads       = Float32[]
    se3_frames = Motor[]

    ra = port_a.r_bore_mm
    rb = port_b.r_bore_mm

    # Straight overlap inside port_a flange bore → flush exit at pa → lead stub p0
    push!(pts, pa - ov * ta); push!(rads, ra); push!(se3_frames, M_a)
    push!(pts, pa);           push!(rads, ra); push!(se3_frames, M_a)

    # C¹ cubic Hermite 3D sweep + PGA slerp_se3 geodesic orientation frames
    for i in 0:(n_pts - 1)
        u  = Float32(i) / Float32(n_pts - 1)
        u2 = u * u
        u3 = u2 * u
        h00 =  2f0*u3 - 3f0*u2 + 1f0
        h10 =      u3 - 2f0*u2 + u
        h01 = -2f0*u3 + 3f0*u2
        h11 =      u3 -     u2
        pt  = h00 * p0 + h10 * T0 + h01 * p1 + h11 * T1
        r   = ra * (1f0 - u) + rb * u
        push!(pts, pt)
        push!(rads, r)
        push!(se3_frames, slerp_se3(M_a, M_b_in, u))
    end

    # Straight arrival stub pb → overlap inside port_b flange bore
    push!(pts, pb);           push!(rads, rb); push!(se3_frames, M_b_in)
    push!(pts, pb + ov * tb); push!(rads, rb); push!(se3_frames, M_b_in)

    (pts = pts, rads = rads, se3_frames = se3_frames, M_start = M_a, M_end = M_b_in)
end

# Build a hollow transfer duct (outer pressure wall + mating flanges + stiffening rings,
# and inner fluid bore Lattice) between two PortFrames.
function _build_duct_lattices(port_a::PortFrame, port_b::PortFrame, wall_t::Float32;
                              lead_mm::Float32 = 6.0f0,
                              tangent_scale::Float32 = 0.72f0,
                              overlap_mm::Float32 = 6.0f0)
    route = route_se3_duct(port_a, port_b;
                           n_pts = 48, lead_mm = lead_mm,
                           tangent_scale = tangent_scale, overlap_mm = overlap_mm)
    pts  = route.pts
    rads = route.rads
    n    = length(pts)

    outer_lat = Lattice()
    bore_lat  = Lattice()

    # Outer wall runs strictly between flange faces (indices 2 .. n-1) so it doesn't
    # protrude into internal pump/engine cavities; bore runs 1 .. n for clean punch-through!
    for i in 2:(n - 2)
        add_beam!(outer_lat, pts[i], pts[i + 1], rads[i] + wall_t, rads[i + 1] + wall_t;
                  round_caps = true)
    end
    for i in 1:(n - 1)
        add_beam!(bore_lat, pts[i], pts[i + 1], rads[i], rads[i + 1]; round_caps = true)
    end

    # Mating counter-flanges flush against port_a and port_b
    ta = motor_zaxis(port_a.motor)
    tb = motor_zaxis(port_b.motor)
    pa = motor_origin(port_a.motor)
    pb = motor_origin(port_b.motor)
    flg_t = max(wall_t * 1.25f0, 3.8f0)
    add_beam!(outer_lat, pa, pa + flg_t * ta, port_a.r_flange_mm, port_a.r_flange_mm; round_caps=false)
    add_beam!(outer_lat, pb, pb + flg_t * tb, port_b.r_flange_mm, port_b.r_flange_mm; round_caps=false)

    # Two PGA-placed stiffening collars along the curved duct at ~35% and ~65% arc length
    for frac in (0.35, 0.65)
        idx = clamp(round(Int, 2 + frac * (n - 4)), 3, n - 3)
        dir = normalize(pts[idx + 1] - pts[idx - 1])
        rc  = rads[idx] + wall_t + 2.2f0
        add_beam!(outer_lat, pts[idx] - 2.0f0 * dir, pts[idx] + 2.0f0 * dir, rc, rc; round_caps=false)
    end

    (outer_lat = outer_lat, bore_lat = bore_lat, route = route)
end

# Evaluate exact outer wall radius of the monolithic rocket engine at elevation `z`.
@inline function _engine_outer_radius_at(e::RocketEngineSizing, gp, z::Float64)
    n  = e.nozzle
    zc = clamp(z, n.z_exit_mm, e.z_face_mm)
    ri = _nozzle_inner_radius(zc, n.R_throat_mm, n.R_chamber_mm, n.R_exit_mm, n.L_conv_mm, n.L_div_mm)
    sl = _nozzle_inner_slope(zc,  n.R_throat_mm, n.R_chamber_mm, n.R_exit_mm, n.L_conv_mm, n.L_div_mm)
    sc = sqrt(1.0 + sl * sl)
    w  = 1.0 - exp(-(zc / max(0.85 * n.R_throat_mm, 12.0))^2)
    rc = n.r_ch_throat_mm + (n.r_ch_max_mm - n.r_ch_throat_mm) * w
    Float32(ri + (e.spec.t_hot_mm + 2.0 * rc + gp.t_cold) * sc)
end

@inline function _cubic_hermite_pts(p0::Vec3, t0::Vec3, p1::Vec3, t1::Vec3,
                                    k0::Float32, k1::Float32, n_pts::Int;
                                    include_first::Bool = true)
    d  = norm(p1 - p0)
    T0 = k0 * d * t0
    T1 = k1 * d * t1
    i0 = include_first ? 0 : 1
    Vec3[let u = Float32(i) / Float32(n_pts - 1), u2 = u * u, u3 = u2 * u
             (2f0*u3 - 3f0*u2 + 1f0)*p0 + (u3 - 2f0*u2 + u)*T0 +
             (-2f0*u3 + 3f0*u2)*p1 + (u3 - u2)*T1
         end for i in i0:(n_pts - 1)]
end

"""
    route_nozzle_hugging_duct(port_a::PortFrame, port_b::PortFrame,
                              e::RocketEngineSizing; wall_t_mm=3.0f0,
                              standoff_mm=5.5f0, lead_mm=6.0f0,
                              overlap_mm=7.0f0) → NamedTuple

Route a C¹-smooth 3D cryogenic downcomer duct from the CH₄ e-pump discharge
(`port_a`) that curves cleanly around the mounting flange, **hugs the exact
outer contour of the combustion chamber, throat waist, and Rao parabolic bell**
at a constant standoff (`standoff_mm`) in the `y = 0` plane, and sweeps into
the bottom-skirt radial Fuel port (`port_b`) flush along `-X`.
"""
function route_nozzle_hugging_duct(port_a::PortFrame, port_b::PortFrame,
                                   e::RocketEngineSizing;
                                   wall_t_mm::Real = 3.0f0,
                                   standoff_mm::Real = 5.5f0,
                                   lead_mm::Real = 6.0f0,
                                   overlap_mm::Real = 7.0f0)
    gp = _rocket_engine_geometry_params(e)
    M_a    = port_a.motor
    M_flip = Motor(make_rotor_from_axis(Vec3(1f0, 0f0, 0f0), Float32(π)))
    M_b_in = port_b.motor * M_flip

    pa = motor_origin(M_a)
    pb = motor_origin(port_b.motor)
    ta = motor_zaxis(M_a)
    tb = motor_zaxis(M_b_in)       # (-1, 0, 0) entering +X port

    ra = port_a.r_bore_mm
    rb = port_b.r_bore_mm
    wt = Float32(wall_t_mm)
    st = Float32(standoff_mm)
    ld = Float32(lead_mm)
    ov = Float32(overlap_mm)
    r_outer_avg = 0.5f0 * (ra + rb) + wt

    @inline r_hug(z::Float64) = _engine_outer_radius_at(e, gp, z) + r_outer_avg + st

    # Segment 1: Upper 3D transition from pump discharge → chamber tangent (y = 0)
    z_top = min(e.z_face_mm - 55.0, max(e.nozzle.L_conv_mm + 25.0, 58.0))
    z_bot = max(e.nozzle.z_exit_mm + 40.0, gp.z_mani_lo + 30.0)
    p_start = pa + ld * ta
    p_top   = Vec3(r_hug(z_top), 0f0, Float32(z_top))
    seg1    = _cubic_hermite_pts(p_start, ta, p_top, Vec3(0f0, 0f0, -1f0),
                                 0.52f0, 0.72f0, 26; include_first = true)

    # Segment 2: Exact Rao chamber → throat waist → diverging bell hug in y = 0 plane!
    n_hug = 36
    seg2  = Vec3[let z = z_top + (z_bot - z_top) * (i / (n_hug - 1))
                     Vec3(r_hug(z), 0f0, Float32(z))
                 end for i in 1:(n_hug - 1)]

    # Segment 3: Smooth bottom elbow around teardrop torus → flush -X entry into port_b
    p_bot = seg2[end]
    dr_dz = (r_hug(z_bot - 0.5) - r_hug(z_bot + 0.5)) / 1.0f0   # dx per -dz
    t_bot = normalize(Vec3(dr_dz, 0f0, -1f0))
    p_in  = pb - ld * tb                                         # +6 mm outside port_b
    p_kn  = Vec3(Float32(gp.x_port_lo) + 17.0f0, 0f0, Float32(gp.z_mani_lo) + 12.0f0)
    t_kn  = normalize(Vec3(0.25f0, 0f0, -1f0))
    seg3a = _cubic_hermite_pts(p_bot, t_bot, p_kn, t_kn, 0.70f0, 0.70f0, 14; include_first = false)
    seg3b = _cubic_hermite_pts(p_kn,  t_kn,  p_in, tb,   0.85f0, 0.85f0, 14; include_first = false)

    # Assemble full centerline (with internal bore overlaps at both port mouths)
    pts = Vec3[pa - ov * ta, pa]
    append!(pts, seg1)
    append!(pts, seg2)
    append!(pts, seg3a)
    append!(pts, seg3b)
    push!(pts, pb)
    push!(pts, pb + ov * tb)

    # Arc-length parameterized smooth radius taper + PGA slerp_se3 orientation frames
    n_tot = length(pts)
    cum_s = zeros(Float32, n_tot)
    for i in 2:n_tot
        cum_s[i] = cum_s[i - 1] + norm(pts[i] - pts[i - 1])
    end
    s_tot = max(cum_s[end], 1f-3)
    rads       = Vector{Float32}(undef, n_tot)
    se3_frames = Vector{Motor}(undef, n_tot)
    for i in 1:n_tot
        u = clamp(cum_s[i] / s_tot, 0f0, 1f0)
        rads[i]       = ra * (1f0 - u) + rb * u
        se3_frames[i] = slerp_se3(M_a, M_b_in, u)
    end

    (pts = pts, rads = rads, se3_frames = se3_frames, M_start = M_a, M_end = M_b_in,
     z_hug_range = (z_bot, z_top), r_hug_fn = r_hug)
end

function _build_nozzle_hugging_duct_lattices(port_a::PortFrame, port_b::PortFrame,
                                             e::RocketEngineSizing, wall_t::Float32;
                                             standoff_mm::Float32 = 5.5f0)
    gp    = _rocket_engine_geometry_params(e)
    route = route_nozzle_hugging_duct(port_a, port_b, e;
                                      wall_t_mm = wall_t, standoff_mm = standoff_mm)
    pts  = route.pts
    rads = route.rads
    n    = length(pts)

    outer_lat = Lattice()
    bore_lat  = Lattice()

    for i in 2:(n - 2)
        add_beam!(outer_lat, pts[i], pts[i + 1], rads[i] + wall_t, rads[i + 1] + wall_t;
                  round_caps = true)
    end
    for i in 1:(n - 1)
        add_beam!(bore_lat, pts[i], pts[i + 1], rads[i], rads[i + 1]; round_caps = true)
    end

    # Mating counter-flanges flush at pump discharge and engine skirt Fuel inlet
    ta = motor_zaxis(port_a.motor)
    tb = motor_zaxis(port_b.motor)
    pa = motor_origin(port_a.motor)
    pb = motor_origin(port_b.motor)
    flg_t = max(wall_t * 1.25f0, 3.8f0)
    add_beam!(outer_lat, pa, pa + flg_t * ta, port_a.r_flange_mm, port_a.r_flange_mm; round_caps=false)
    add_beam!(outer_lat, pb, pb + flg_t * tb, port_b.r_flange_mm, port_b.r_flange_mm; round_caps=false)

    # Two integral clamp collars + radial standoffs anchoring the hugging tube to the
    # nozzle throat waist (z = 0) and mid Rao bell (z = -46 mm) — zero bore obstruction!
    for z_cl in (0.0, -46.0)
        # Find nearest centerline point to z_cl in the contoured section
        _, idx = findmin(i -> (i < 10 || i > n - 10) ? Inf32 : abs(pts[i][3] - Float32(z_cl)), 1:n)
        dir    = normalize(pts[idx + 1] - pts[idx - 1])
        rc_col = rads[idx] + wall_t + 2.0f0
        add_beam!(outer_lat, pts[idx] - 2.2f0 * dir, pts[idx] + 2.2f0 * dir, rc_col, rc_col; round_caps=false)
        # Sleek radial saddle bracket from nozzle outer jacket to pipe clamp collar
        r_noz = _engine_outer_radius_at(e, gp, z_cl)
        p_wall = Vec3(r_noz - 0.8f0, 0f0, Float32(z_cl))
        p_pipe = Vec3(pts[idx][1] - rads[idx] - 0.5f0 * wall_t, 0f0, Float32(z_cl))
        add_beam!(outer_lat, p_wall, p_pipe, 3.2f0, 2.8f0; round_caps=false)
    end

    (outer_lat = outer_lat, bore_lat = bore_lat, route = route)
end

# Build a finned brushless electric motor housing bolted to a pump's rear `-Z` flange,
# transformed into world space by `M_pump`.
function _build_electric_motor_can(s::CentrifugalPumpSizing, R_mot::Float64, L_mot::Float64,
                                   M_pump::Motor, dom::SparseGrid)
    p     = s.spec
    clr   = Float32(p.clearance_mm)
    t_cas = Float32(s.t_casing_mm)
    r_sh  = Float32(s.r_shaft_mm)
    R_flg = Float32(s.R_motor_flange_mm)
    R_blt = Float32(s.R_motor_bolt_mm)
    r_blt = Float32(p.r_bolt_mm)
    R_m   = Float32(R_mot)
    L_m   = Float32(L_mot)
    t_w   = 3.4f0
    n_fins = 12

    z_flange_top = -clr - max(t_cas * 1.4f0, 4.5f0)  # mates flush with pump rear flange!
    z_flange_bot = z_flange_top - 4.8f0
    z_mot_bot    = z_flange_top - L_m
    z_end_cap    = z_mot_bot - 4.5f0
    r_bore_in    = max(r_sh + clr + 3.5f0, R_m - t_w)

    # Analytic finned motor housing SDF in local pump frame (100% hollow around pump shaft!)
    function motor_can_local_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        θ = atan(y, x)

        # (a) Mating front flange bolted to pump rear flange
        d_flg = max(r - R_flg, max(z_flange_bot - z, z - z_flange_top))

        # (b) Main cylindrical stator housing
        d_cyl = max(r - R_m, max(z_mot_bot - z, z - z_flange_top))

        # (c) 12 periodic radial axial cooling fins along stator barrel
        period = Float32(2π / n_fins)
        dθ = mod(θ + 0.5f0 * period, period) - 0.5f0 * period
        d_fin_w = abs(dθ) * max(r, 1f0) - 1.15f0
        d_fin_r = max((R_m - 1.2f0) - r, r - (R_m + 3.0f0))
        d_fin_z = max((z_mot_bot + 4.0f0) - z, z - (z_flange_bot - 2.0f0))
        d_fins  = max(d_fin_w, max(d_fin_r, d_fin_z))

        # (d) Tapered rear endbell cap
        d_cap = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_end_cap),
                                 Vec3(0f0, 0f0, z_mot_bot), 0.78f0 * R_m, R_m)

        d_outer = min(min(d_flg, _smin(d_cyl, d_fins, 0.8f0)), d_cap)

        # (e) Hollow rotor/stator cavity (clears pump drive shaft + rear bearing cleanly!)
        d_cav = max(r - r_bore_in, max((z_mot_bot + 1.5f0) - z, z - (z_flange_top + 2.0f0)))
        max(d_outer, -d_cav)
    end

    can_grid = voxelize_on(pt -> motor_can_local_sdf(motor_to_local(M_pump, pt)), dom; verbose=false)

    # Subtract 6 matching bolt holes on mating flange (PGA radial_copies)
    z_axis = pga_zaxis()
    bolts = radial_copies(Vec3(R_blt, 0f0, 0f0), p.n_motor_bolts - 1, z_axis...)
    res = voxel_size(dom)
    bolt_lat = Lattice()
    for b in bolts
        add_beam!(bolt_lat,
                  Vec3(b[1], b[2], z_flange_bot - 2f0 * res),
                  Vec3(b[1], b[2], z_flange_top + 2f0 * res),
                  r_blt, r_blt; round_caps = false)
    end
    bolt_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(bolt_grid, transform_lattice(bolt_lat, M_pump))
    sparse_subtract!(can_grid, bolt_grid)
    sparse_compact!(can_grid; min_abs = 2.5f0 * res)
    can_grid
end

# ─────────────────────────────────────────────────────────────
# 4. COMPLETE PROPULSION ASSEMBLY BUILDER
# ─────────────────────────────────────────────────────────────

"""
    PropulsionAssemblyModel

Complete voxelized 10 kN Methalox electric-pump-fed propulsion powerpack on one
shared `SparseGrid`:
- `static_solid`  : Engine + LOX pump casing + CH₄ pump casing + both curved SE(3)
                    cryogenic ducts + both finned electric motor cans + mounting truss
- `lox_impeller`  : Standalone rotating LOX pump rotor (inducer + impeller + shaft)
- `fuel_impeller` : Standalone rotating CH₄ pump rotor (inducer + impeller + shaft)
- `assembly`      : Full combined union (`static_solid ∪ lox_impeller ∪ fuel_impeller`)
"""
struct PropulsionAssemblyModel
    sizing              :: PropulsionAssemblySizing
    resolution_mm       :: Float32
    static_solid        :: SparseGrid
    lox_impeller        :: SparseGrid
    fuel_impeller       :: SparseGrid
    assembly            :: SparseGrid
    # World-space PGA PortFrames
    engine_ox_port      :: PortFrame
    engine_fuel_port    :: PortFrame
    lox_suction_port    :: PortFrame
    lox_discharge_port  :: PortFrame
    fuel_suction_port   :: PortFrame
    fuel_discharge_port :: PortFrame
    # Duct centerline trajectories (for diagnostics & plotting)
    lox_duct_pts        :: Vector{Vec3}
    fuel_duct_pts       :: Vector{Vec3}
    # End-to-end 3D verification probe points
    lox_suction_probe   :: Vec3
    lox_volute_probe    :: Vec3
    lox_duct_mid_probe  :: Vec3
    fuel_suction_probe  :: Vec3
    fuel_volute_probe   :: Vec3
    fuel_duct_mid_probe :: Vec3
    fuel_plenum_probe   :: Vec3
    chamber_probe       :: Vec3
    throat_probe        :: Vec3
    throat_ch_centers   :: Vector{Vec3}
end

"""
    build_propulsion_assembly(sizing::PropulsionAssemblySizing;
                              resolution=0.45f0, verbose=true) → PropulsionAssemblyModel

Assemble the entire Methalox propulsion powerpack on one shared `SparseGrid`
using PGA `Motor` port frames, `slerp_se3` curved transfer ducts, and `Lattice`
structural mounting struts.
"""
function build_propulsion_assembly(a::PropulsionAssemblySizing;
                                   resolution::Real = 0.45f0,
                                   verbose::Bool = true)
    res    = Float32(resolution)
    e      = a.engine
    s_lox  = a.lox_pump
    s_fuel = a.fuel_pump
    gp     = _rocket_engine_geometry_params(e)

    # 1. Transform all component PortFrames into world space via PGA Motor composition!
    eng_ports        = rocket_engine_ports(e)
    lox_ports_local  = centrifugal_pump_ports(s_lox)
    fuel_ports_local = centrifugal_pump_ports(s_fuel)

    eng_ox_w   = transform_port(eng_ports.ox_inlet,         a.M_engine)
    eng_fuel_w = transform_port(eng_ports.fuel_inlet,       a.M_engine)
    lox_suc_w  = transform_port(lox_ports_local.suction,    a.M_lox_pump)
    lox_dis_w  = transform_port(lox_ports_local.discharge,  a.M_lox_pump)
    fuel_suc_w = transform_port(fuel_ports_local.suction,   a.M_fuel_pump)
    fuel_dis_w = transform_port(fuel_ports_local.discharge, a.M_fuel_pump)

    # 2. Route both 3D curved transfer ducts:
    #    - LOX  : PGA SE(3) crossover duct arching cleanly into the axial `+Z` LOX dome
    #    - CH₄  : Nozzle-contour-hugging downcomer (`route_nozzle_hugging_duct`) following
    #             the exact chamber → throat waist → Rao bell outer shape into the skirt port!
    wall_t = Float32(a.spec.duct_wall_t_mm)
    lox_duct  = _build_duct_lattices(lox_dis_w, eng_ox_w, wall_t;
                                     lead_mm = 7.0f0, tangent_scale = 0.78f0, overlap_mm = 7.0f0)
    fuel_duct = _build_nozzle_hugging_duct_lattices(fuel_dis_w, eng_fuel_w, e, wall_t;
                                                    standoff_mm = 5.5f0)

    # 3. Compute exact conservative 6-face assembly bounding box
    lox_orig  = motor_origin(a.M_lox_pump)
    fuel_orig = motor_origin(a.M_fuel_pump)
    lox_duct_lo,  lox_duct_hi  = lattice_bbox(lox_duct.outer_lat;  pad = 4f0)
    fuel_duct_lo, fuel_duct_hi = lattice_bbox(fuel_duct.outer_lat; pad = 4f0)

    R_lox_ext  = Float32(s_lox.R_tip_mm + s_lox.spec.clearance_mm + 2 * s_lox.r_vol_throat_mm + s_lox.t_casing_mm + 8.0)
    R_lox_ext  = max(R_lox_ext, Float32(s_lox.R_motor_flange_mm + 5.0))
    R_fuel_ext = Float32(s_fuel.R_tip_mm + s_fuel.spec.clearance_mm + 2 * s_fuel.r_vol_throat_mm + s_fuel.t_casing_mm + 8.0)
    R_fuel_ext = max(R_fuel_ext, Float32(s_fuel.R_motor_flange_mm + 5.0))

    z_lox_bot  = lox_orig[3]  - Float32(s_lox.spec.clearance_mm + max(s_lox.t_casing_mm*1.4, 4.5) + a.L_motor_lox_mm + 8.0)
    z_fuel_bot = fuel_orig[3] - Float32(s_fuel.spec.clearance_mm + max(s_fuel.t_casing_mm*1.4, 4.5) + a.L_motor_fuel_mm + 8.0)
    z_lox_top  = motor_origin(lox_suc_w.motor)[3]  + 4f0
    z_fuel_top = motor_origin(fuel_suc_w.motor)[3] + 4f0

    R_eng_ext  = max(Float32(e.R_mount_flange_mm),
                     Float32(gp.R_torus_lo + gp.r_mani + gp.t_mani_sh))
    pad = 8f0 * res + 8.0f0
    x_lo = min(lox_orig[1] - R_lox_ext, lox_duct_lo[1], -R_eng_ext) - pad
    x_hi = max(fuel_orig[1] + R_fuel_ext, fuel_duct_hi[1], Float32(gp.x_port_lo) + 6f0, R_eng_ext) + pad
    y_lo = min(-R_lox_ext, -R_fuel_ext, -R_eng_ext,
               lox_duct_lo[2], fuel_duct_lo[2]) - pad
    y_hi = max(R_lox_ext + Float32(s_lox.L_diffuser_mm), R_fuel_ext + Float32(s_fuel.r_discharge_mm + 8.0),
               R_eng_ext, lox_duct_hi[2], fuel_duct_hi[2]) + pad
    z_lo = min(Float32(e.nozzle.z_exit_mm), z_lox_bot, z_fuel_bot, fuel_duct_lo[3]) - pad
    z_hi = max(Float32(gp.z_ox_top), z_lox_top, z_fuel_top, lox_duct_hi[3]) + pad

    t0 = time()
    dom = make_grid(Vec3(x_lo, y_lo, z_lo), Vec3(x_hi, y_hi, z_hi), res; bg_value = 10f0 * res)
    if verbose
        println("\n=== build_propulsion_assembly (10 kN Methalox Powerpack, res=$(res) mm) ===")
        @printf("  Domain : %d×%d×%d voxels  (%.0f × %.0f × %.0f mm)\n",
                dom.dims[1], dom.dims[2], dom.dims[3],
                x_hi - x_lo, y_hi - y_lo, z_hi - z_lo)
    end

    # 4. Build central monolithic Rocket Engine on `dom`
    eng_model = build_rocket_engine(e; dom = dom, add_dome_truss = true, verbose = false)
    static_solid = eng_model.solid

    # 5. Build LOX & CH₄ e-Pumps directly into their PGA `Motor` frames on `dom`
    lox_model  = build_centrifugal_pump(s_lox;  dom = dom, M_world = a.M_lox_pump,  verbose = false)
    fuel_model = build_centrifugal_pump(s_fuel; dom = dom, M_world = a.M_fuel_pump, verbose = false)

    sparse_union!(static_solid, lox_model.casing)
    sparse_union!(static_solid, fuel_model.casing)

    # 6. Build & bolt finned brushless electric motor cans behind both pumps
    lox_motor_can  = _build_electric_motor_can(s_lox,  a.R_motor_lox_mm,  a.L_motor_lox_mm,  a.M_lox_pump,  dom)
    fuel_motor_can = _build_electric_motor_can(s_fuel, a.R_motor_fuel_mm, a.L_motor_fuel_mm, a.M_fuel_pump, dom)
    sparse_union!(static_solid, lox_motor_can)
    sparse_union!(static_solid, fuel_motor_can)

    # 7. Union outer walls of BOTH 3D curved PGA SE(3) ducts, then subtract their fluid bores!
    ducts_outer_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(ducts_outer_grid, lox_duct.outer_lat)
    rasterize_lattice!(ducts_outer_grid, fuel_duct.outer_lat)
    sparse_union!(static_solid, ducts_outer_grid)

    ducts_bore_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(ducts_bore_grid, lox_duct.bore_lat)
    rasterize_lattice!(ducts_bore_grid, fuel_duct.bore_lat)
    sparse_subtract!(static_solid, ducts_bore_grid)

    # 8. Build triangulated `Lattice` structural mounting truss tying both pump powerpacks
    #    to the engine's 12-bolt mounting ring (avoiding bolt holes via half-pitch angles!)
    truss_lat = Lattice()
    r_st = Float32(a.spec.strut_radius_mm)
    R_eng_ring = Float32(e.R_mount_flange_mm - 2.5)
    z_eng_ring = Float32(e.z_face_mm)

    # LOX pump side (-X): anchor at ±15° around -X on engine mount ring → LOX motor flange & rear endbell
    z_lox_flg_loc = -Float32(s_lox.spec.clearance_mm + max(s_lox.t_casing_mm * 1.4, 4.5) + 2.4)
    z_lox_bot_loc = z_lox_flg_loc - Float32(a.L_motor_lox_mm) + 6f0
    R_lox_anc     = Float32(s_lox.R_motor_flange_mm - 2.5)
    R_lox_bot_anc = Float32(a.R_motor_lox_mm - 1.5)
    for sgn in (-1f0, 1f0)
        θ_e = Float32(π) + sgn * Float32(deg2rad(15.0))
        p_eng = Vec3(R_eng_ring * cos(θ_e), R_eng_ring * sin(θ_e), z_eng_ring)
        p_top = apply_motor(a.M_lox_pump, Vec3(R_lox_anc * cos(sgn * 0.45f0),
                                               R_lox_anc * sin(sgn * 0.45f0), z_lox_flg_loc))
        p_bot = apply_motor(a.M_lox_pump, Vec3(R_lox_bot_anc * cos(sgn * 0.40f0),
                                               R_lox_bot_anc * sin(sgn * 0.40f0), z_lox_bot_loc))
        add_beam!(truss_lat, p_eng, p_top, r_st, r_st)
        add_beam!(truss_lat, p_eng, p_bot, r_st * 0.9f0, r_st * 0.9f0)
    end

    # CH₄ Fuel pump side (+X): anchor at ±15° around +X on engine mount ring → Fuel motor flange & rear endbell
    # Compute engine-facing direction directly in the fuel pump's local frame via inverse PGA Rotor!
    v_eng_loc      = apply_rotor(rotor_reverse(motor_rotor(a.M_fuel_pump)), Vec3(-1f0, 0f0, 0f0))
    θ_eng_fuel_loc = atan(v_eng_loc[2], v_eng_loc[1])
    z_fuel_flg_loc = -Float32(s_fuel.spec.clearance_mm + max(s_fuel.t_casing_mm * 1.4, 4.5) + 2.4)
    z_fuel_bot_loc = z_fuel_flg_loc - Float32(a.L_motor_fuel_mm) + 6f0
    R_fuel_anc     = Float32(s_fuel.R_motor_flange_mm - 2.5)
    R_fuel_bot_anc = Float32(a.R_motor_fuel_mm - 1.5)
    for sgn in (-1f0, 1f0)
        θ_e = sgn * Float32(deg2rad(15.0))
        p_eng = Vec3(R_eng_ring * cos(θ_e), R_eng_ring * sin(θ_e), z_eng_ring)
        θ_l = θ_eng_fuel_loc - sgn * 0.42f0
        p_top = apply_motor(a.M_fuel_pump, Vec3(R_fuel_anc * cos(θ_l),
                                                R_fuel_anc * sin(θ_l), z_fuel_flg_loc))
        p_bot = apply_motor(a.M_fuel_pump, Vec3(R_fuel_bot_anc * cos(θ_l),
                                                R_fuel_bot_anc * sin(θ_l), z_fuel_bot_loc))
        add_beam!(truss_lat, p_eng, p_top, r_st, r_st)
        add_beam!(truss_lat, p_eng, p_bot, r_st * 0.9f0, r_st * 0.9f0)
    end

    truss_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(truss_grid, truss_lat)
    sparse_union!(static_solid, truss_grid)
    # Re-subtract duct bores in case any truss beam grazed a duct outer wall
    sparse_subtract!(static_solid, ducts_bore_grid)
    sparse_compact!(static_solid; min_abs = 2.5f0 * res)

    # Full combined assembly (static structure + both rotating impellers)
    assembly_grid = sparse_union(static_solid, lox_model.impeller)
    sparse_union!(assembly_grid, fuel_model.impeller)
    sparse_compact!(assembly_grid; min_abs = 2.5f0 * res)

    if verbose
        v_stat = sparse_volume_mm3(static_solid)        * 1e-3
        v_loxr = sparse_volume_mm3(lox_model.impeller)  * 1e-3
        v_flr  = sparse_volume_mm3(fuel_model.impeller) * 1e-3
        @printf("  Static : %s  (%.1f cm³)\n", string(static_solid), v_stat)
        @printf("  Rotors : LOX=%.1f cm³  CH4=%.1f cm³   Total mass (Inconel/CuCrZr avg) ≈ %.2f kg\n",
                v_loxr, v_flr, (v_stat + v_loxr + v_flr) * 8.3e-3)
        @printf("  Built  : %.2fs\n", time() - t0)
    end

    lox_mid_pt  = lox_duct.route.pts[div(length(lox_duct.route.pts), 2)]
    fuel_mid_pt = fuel_duct.route.pts[div(length(fuel_duct.route.pts), 2)]

    PropulsionAssemblyModel(
        a, res, static_solid, lox_model.impeller, fuel_model.impeller, assembly_grid,
        eng_ox_w, eng_fuel_w, lox_suc_w, lox_dis_w, fuel_suc_w, fuel_dis_w,
        lox_duct.route.pts, fuel_duct.route.pts,
        lox_model.inlet_probe_pt, lox_model.volute_probe_pt, lox_mid_pt,
        fuel_model.inlet_probe_pt, fuel_model.volute_probe_pt, fuel_mid_pt,
        eng_model.fuel_plenum_pt, eng_model.chamber_probe_pt, eng_model.throat_probe_pt,
        eng_model.throat_ch_centers)
end

# ─────────────────────────────────────────────────────────────
# 5. END-TO-END 3D SYSTEM VERIFICATION
# ─────────────────────────────────────────────────────────────

"""
    verify_propulsion_assembly(model::PropulsionAssemblyModel; verbose=true) → NamedTuple

End-to-end 3D voxel flood-fill & rotor-stator interference verification across
the ENTIRE electric-pump-fed Methalox propulsion system:
1. `lox_end_to_end`          : LOX e-Pump suction → volute → SE(3) duct → LOX dome → swirl posts → chamber & throat.
2. `fuel_end_to_end`         : CH₄ e-Pump suction → volute → SE(3) duct → skirt torus → every regen channel → Fuel plenum → chamber & throat.
3. `zero_internal_cross_leak`: With combustion chamber plugged below injector face, LOX and CH₄ circuits are 100% disjoint.
4. `zero_exterior_leak`      : Zero wall breach anywhere on pumps, curved ducts, or engine jacket.
5. `zero_rotor_stator_clash` : Both impellers + shafts spin freely with 0.0 mm³ overlap against all static structure & motor cans.
6. `no_bbox_clipping`        : Strict non-zero margin on all 6 domain faces.
"""
function verify_propulsion_assembly(model::PropulsionAssemblyModel; verbose::Bool = true)
    g   = model.static_solid
    a   = model.sizing
    e   = a.engine
    res = model.resolution_mm
    nx, ny, nz = g.dims

    lox_in_idx   = _world_to_idx(g, model.lox_suction_probe)
    lox_vol_idx  = _world_to_idx(g, model.lox_volute_probe)
    lox_mid_idx  = _world_to_idx(g, model.lox_duct_mid_probe)
    fuel_in_idx  = _world_to_idx(g, model.fuel_suction_probe)
    fuel_vol_idx = _world_to_idx(g, model.fuel_volute_probe)
    fuel_mid_idx = _world_to_idx(g, model.fuel_duct_mid_probe)
    fpl_idx      = _world_to_idx(g, model.fuel_plenum_probe)
    ch_idx       = _world_to_idx(g, model.chamber_probe)
    th_idx       = _world_to_idx(g, model.throat_probe)

    # Suction & shaft-seal cap planes in each pump's local frame (exact!)
    M_lox  = a.M_lox_pump
    M_fuel = a.M_fuel_pump
    z_lox_suc_cap  = motor_to_local(M_lox,  Vec3(g.xs[lox_in_idx[1]],  g.ys[lox_in_idx[2]],  g.zs[lox_in_idx[3]]))[3]
    z_fuel_suc_cap = motor_to_local(M_fuel, Vec3(g.xs[fuel_in_idx[1]], g.ys[fuel_in_idx[2]], g.zs[fuel_in_idx[3]]))[3]
    z_lox_seal     = -Float32(a.lox_pump.spec.clearance_mm)
    z_fuel_seal    = -Float32(a.fuel_pump.spec.clearance_mm)
    R_lox_seal_cap = Float32(a.lox_pump.R_motor_flange_mm)
    R_fuel_seal_cap= Float32(a.fuel_pump.R_motor_flange_mm)

    # Chamber hot-face plug plane for internal isolation pass
    z_plug     = Float32(e.z_face_mm + e.spec.recess_mm) + 0.5f0 * res
    z_face_lo  = Float32(e.z_face_mm) - 2f0
    R_plug_lim = Float32(e.nozzle.R_chamber_mm) - 0.5f0 * res

    # Precompute pump origins & suction cap circles for O(1) per-voxel checks
    lox_o  = motor_origin(M_lox)
    fuel_o = motor_origin(M_fuel)
    R_lox_suc_cap  = Float32(a.lox_pump.r_inlet_mm + a.lox_pump.t_casing_mm + 2.0)
    R_fuel_suc_cap = Float32(a.fuel_pump.r_inlet_mm + a.fuel_pump.t_casing_mm + 2.0)

    function bfs_system(start_idx::NTuple{3,Int}; plug_chamber::Bool)
        visited = falses(nx, ny, nz)
        g[start_idx...] < 0f0 && return (visited, 0)
        queue = NTuple{3,Int}[start_idx]
        visited[start_idx...] = true
        head = 1
        while head <= length(queue)
            i, j, k = queue[head]; head += 1
            for (di, dj, dk) in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
                ii, jj, kk = i + di, j + dj, k + dk
                (1 <= ii <= nx && 1 <= jj <= ny && 1 <= kk <= nz) || continue
                @inbounds visited[ii, jj, kk] && continue
                xg = g.xs[ii]; yg = g.ys[jj]; zg = g.zs[kk]

                # Cap LOX pump suction mouth (+Z_local) and rear shaft seal (-Z_local)
                dx_l = xg - lox_o[1]; dy_l = yg - lox_o[2]; dz_l = zg - lox_o[3]
                r2_l = dx_l*dx_l + dy_l*dy_l
                if r2_l < R_lox_suc_cap^2 && dz_l > z_lox_suc_cap
                    continue
                end
                if r2_l < R_lox_seal_cap^2 && dz_l < z_lox_seal && dz_l > z_lox_seal - 8f0
                    continue
                end

                # Cap CH₄ pump suction mouth (+Z_local) and rear shaft seal (-Z_local)
                # (M_fuel_pump rotates only around Z, so z_local == zg - fuel_o[3]!)
                dx_f = xg - fuel_o[1]; dy_f = yg - fuel_o[2]; dz_f = zg - fuel_o[3]
                r2_f = dx_f*dx_f + dy_f*dy_f
                if r2_f < R_fuel_suc_cap^2 && dz_f > z_fuel_suc_cap
                    continue
                end
                if r2_f < R_fuel_seal_cap^2 && dz_f < z_fuel_seal && dz_f > z_fuel_seal - 8f0
                    continue
                end

                # Optional plug at engine injector exit surface (follows conical vault in LPBF mode!)
                if plug_chamber
                    r2 = xg * xg + yg * yg
                    if r2 < R_plug_lim * R_plug_lim
                        zv = _engine_vault_z(e, sqrt(r2))
                        if zg <= zv + Float32(e.spec.recess_mm) + 0.5f0 * res && zg >= zv - 2.5f0
                            continue
                        end
                    end
                end

                g[ii, jj, kk] >= 0f0 || continue
                @inbounds visited[ii, jj, kk] = true
                push!(queue, (ii, jj, kk))
            end
        end
        (visited, length(queue))
    end

    # Pass A: chamber plugged — verify complete internal continuity & ZERO cross/exterior leak
    vis_lox_int,  n_lox_int  = bfs_system(lox_in_idx;  plug_chamber = true)
    vis_fuel_int, n_fuel_int = bfs_system(fuel_in_idx; plug_chamber = true)

    lox_to_duct     = vis_lox_int[lox_vol_idx...]  && vis_lox_int[lox_mid_idx...]
    fuel_to_plenum  = vis_fuel_int[fuel_vol_idx...] && vis_fuel_int[fuel_mid_idx...] && vis_fuel_int[fpl_idx...]
    zero_cross_leak = !vis_lox_int[fuel_in_idx...] && !vis_lox_int[fpl_idx...] &&
                      !vis_fuel_int[lox_in_idx...] && !vis_fuel_int[lox_mid_idx...]
    zero_ext_leak   = !vis_lox_int[1, 1, 1]  && !vis_lox_int[nx, ny, nz] &&
                      !vis_fuel_int[1, 1, 1] && !vis_fuel_int[nx, ny, nz]
    zero_hot_burn   = !vis_fuel_int[th_idx...] && !vis_fuel_int[ch_idx...]

    n_open_throat = 0
    for pt in model.throat_ch_centers
        vis_fuel_int[_world_to_idx(g, pt)...] && (n_open_throat += 1)
    end

    # Pass B: open chamber — BOTH pump suctions must flood all the way to chamber & nozzle throat!
    vis_lox_open,  _ = bfs_system(lox_in_idx;  plug_chamber = false)
    vis_fuel_open, _ = bfs_system(fuel_in_idx; plug_chamber = false)
    lox_end_to_end   = lox_to_duct    && vis_lox_open[ch_idx...]  && vis_lox_open[th_idx...]
    fuel_end_to_end  = fuel_to_plenum && vis_fuel_open[ch_idx...] && vis_fuel_open[th_idx...]

    # Rotor-stator interference checks (BOTH impellers vs ENTIRE static structure + motor cans!)
    clash_lox_mm3  = sparse_volume_mm3(sparse_intersect(model.lox_impeller,  model.static_solid))
    clash_fuel_mm3 = sparse_volume_mm3(sparse_intersect(model.fuel_impeller, model.static_solid))
    zero_clash     = (clash_lox_mm3 == 0.0) && (clash_fuel_mm3 == 0.0)

    # 6-face non-clipping check
    bmin_s, bmax_s = sparse_bbox(model.assembly)
    no_clip = (bmin_s[1] > g.xs[1] + res)   && (bmax_s[1] < g.xs[end] - res) &&
              (bmin_s[2] > g.ys[1] + res)   && (bmax_s[2] < g.ys[end] - res) &&
              (bmin_s[3] > g.zs[1] + res)   && (bmax_s[3] < g.zs[end] - res)

    if verbose
        println("\n=== Methalox Propulsion Assembly End-to-End Verification ===")
        println("  LOX suction → volute → SE(3) duct → chamber : $(lox_end_to_end  ? "PASS" : "FAIL")  ($(n_lox_int) vox)")
        println("  CH4 suction → volute → SE(3) duct → plenum  : $(fuel_to_plenum  ? "PASS" : "FAIL")  ($(n_fuel_int) vox)")
        println("  Regen channels open at throat               : $(n_open_throat) / $(e.nozzle.n_channels)  $(n_open_throat == e.nozzle.n_channels ? "PASS" : "FAIL")")
        println("  CH4 full path (pump → regen → chamber)      : $(fuel_end_to_end ? "PASS" : "FAIL")")
        println("  LOX ↔ CH4 internal circuit isolation        : $(zero_cross_leak ? "PASS (ZERO CROSS-LEAK)" : "FAIL (CROSS-LEAK!)")")
        println("  Pressure walls & hot liner sealed           : $((zero_ext_leak && zero_hot_burn) ? "PASS (ZERO LEAK)" : "FAIL (WALL BREACH!)")")
        println("  Dual rotor ↔ stator/motor clearance         : $(zero_clash      ? "PASS (0.0 mm³ clash)" : "FAIL (LOX=$(round(clash_lox_mm3,digits=2)), CH4=$(round(clash_fuel_mm3,digits=2)) mm³)")")
        println("  All 6 domain faces unclipped                : $(no_clip         ? "PASS" : "FAIL (CLIPPED!)")")
    end

    (lox_end_to_end           = lox_end_to_end,
     fuel_to_plenum           = fuel_to_plenum,
     fuel_end_to_end          = fuel_end_to_end,
     channels_open_throat     = n_open_throat,
     n_channels               = e.nozzle.n_channels,
     zero_internal_cross_leak = zero_cross_leak,
     zero_exterior_leak       = zero_ext_leak,
     zero_wall_burn_through   = zero_hot_burn,
     zero_rotor_stator_clash  = zero_clash,
     clash_lox_mm3            = clash_lox_mm3,
     clash_fuel_mm3           = clash_fuel_mm3,
     no_bbox_clipping         = no_clip)
end

# ─────────────────────────────────────────────────────────────
# 6. EXPORT HELPER (FULL ASSEMBLY + AEROSPACE CUTAWAY)
# ─────────────────────────────────────────────────────────────

"""
    export_propulsion_assembly(model::PropulsionAssemblyModel;
                               prefix="propulsion_assembly",
                               output_dir="output",
                               formats=(:stl,),
                               cutaway=true)

Exports:
- `<prefix>.stl`         : Complete external Methalox propulsion powerpack
- `<prefix>_cutaway.stl` : Aerospace `y < 0` cutaway slicing ONLY the static housings
                           (engine, pump volutes, motor cans) while keeping BOTH impellers
                           and BOTH 3D curved PGA SE(3) ducts 100% intact inside!
"""
function export_propulsion_assembly(model::PropulsionAssemblyModel;
                                    prefix::String = "propulsion_assembly",
                                    output_dir::String = "output",
                                    formats = (:stl,),
                                    cutaway::Bool = true)
    mkpath(output_dir)
    base = joinpath(output_dir, prefix)
    st_full = export_mesh(model.assembly, base; formats = formats)

    st_cut = nothing
    if cutaway
        # Slice y < 0 ONLY on static housings; keep BOTH impellers intact inside their volutes!
        cut_mask   = voxelize_on(pt -> pt[2], model.static_solid; verbose = false)
        cut_static = sparse_subtract(model.static_solid, cut_mask)
        cut_asm    = sparse_union(cut_static, model.lox_impeller)
        sparse_union!(cut_asm, model.fuel_impeller)
        st_cut = export_mesh(cut_asm, base * "_cutaway"; formats = formats)
    end
    (full = st_full, cutaway = st_cut)
end
