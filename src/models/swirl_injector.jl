# ============================================================
#  models/swirl_injector.jl — Coupled Bi-Propellant Coaxial
#  Swirl Rocket Injector Head (LEAP 71 / Noyron-style model)
# ============================================================
#
#  Pipeline:
#    SwirlInjectorSpec → size_swirl_injector(spec)
#                      → build_swirl_injector(sizing; resolution)
#                      → verify_injector_integrity(model)
#                      → export_swirl_injector(model)
#
#  Showcases full GaSdf stack:
#    - Physics (src/physics/) : compressible nozzle_size, orifice ΔP,
#      momentum flux ratio J, swirl number S, Lamé/thin-shell dome stress
#    - PGA / GA (src/pga.jl, src/ga_sdf.jl) : `radial_copies` with `pga_zaxis`
#      for coaxial element rings & bolt flange; `make_rotor` + `apply_rotor`
#      for tangential swirl inlet channels around each element
#    - SparseGrid kernel (src/sparse_grid.jl) : `make_grid`, `voxelize_on`,
#      `sparse_offset`, `sparse_union!`, `sparse_subtract!`
#    - First-class Lattice (src/lattice.jl) : internal LOX-dome structural
#      truss ribs + tangential swirl channels rasterized directly in SparseGrid

# ─────────────────────────────────────────────────────────────
# 1. SPECIFICATION & SIZING TYPES
# ─────────────────────────────────────────────────────────────

"""
    SwirlInjectorSpec(; kwargs...)

Engineering specification for a bi-propellant coaxial swirl rocket injector head
(Upper LOX Dome + Lower Fuel Plenum + Coaxial Swirl Elements + Chamber Bolt Flange).
"""
struct SwirlInjectorSpec
    thrust_N           :: Float64
    p_c_Pa             :: Float64
    OF_ratio           :: Float64       # oxidizer-to-fuel mass ratio [-]
    fluid_ox           :: FluidProps
    fluid_fuel         :: FluidProps
    γ_gas              :: Float64
    T_c_K              :: Float64
    M_mol              :: Float64
    expansion_ratio    :: Float64
    contraction_ratio  :: Float64       # A_chamber / A_throat [-]
    dp_frac_ox         :: Float64       # target ΔP_ox / P_c (injector stiffness)
    dp_frac_fuel       :: Float64       # target ΔP_fuel / P_c
    Cd_ox              :: Float64       # LOX swirl orifice discharge coeff [-]
    Cd_fuel            :: Float64       # Fuel coaxial annulus discharge coeff [-]
    n_elements         :: Int           # 7 (1+6) or 19 (1+6+12) coaxial elements
    n_swirl_slots      :: Int           # tangential LOX entry slots per element
    sleeve_t_mm        :: Float64       # LOX post sleeve wall thickness [mm]
    gap_min_mm         :: Float64       # DFM minimum coaxial fuel gap [mm]
    shell_t_min_mm     :: Float64       # DFM minimum outer shell thickness [mm]
    σ_y_Pa             :: Float64       # material yield strength [Pa] (Inconel 718 default)
    safety_factor      :: Float64
    recess_mm          :: Float64       # LOX post recess inside hot face [mm]
    n_bolts            :: Int           # mounting flange bolt count
    r_bolt_mm          :: Float64       # bolt hole radius [mm]
end

function SwirlInjectorSpec(;
        thrust_N          = 25_000.0,
        p_c_Pa            = 3.0e6,
        OF_ratio          = 2.4,
        fluid_ox          = fluid(:lox),
        fluid_fuel        = fluid(:rp1),
        γ_gas             = 1.22,
        T_c_K             = 3500.0,
        M_mol             = 0.022,
        expansion_ratio   = 12.0,
        contraction_ratio = 3.2,
        dp_frac_ox        = 0.20,
        dp_frac_fuel      = 0.15,
        Cd_ox             = 0.58,
        Cd_fuel           = 0.65,
        n_elements        = 7,
        n_swirl_slots     = 3,
        sleeve_t_mm       = 1.8,
        gap_min_mm        = 1.4,
        shell_t_min_mm    = 3.2,
        σ_y_Pa            = 900e6,     # Inconel 718
        safety_factor     = 2.0,
        recess_mm         = 1.6,
        n_bolts           = 12,
        r_bolt_mm         = 2.6)
    n_elements ∈ (7, 19) ||
        error("SwirlInjectorSpec: n_elements must be 7 (1+6) or 19 (1+6+12)")
    n_swirl_slots >= 2 || error("SwirlInjectorSpec: n_swirl_slots must be ≥ 2")
    SwirlInjectorSpec(
        Float64(thrust_N), Float64(p_c_Pa), Float64(OF_ratio),
        fluid_ox, fluid_fuel,
        Float64(γ_gas), Float64(T_c_K), Float64(M_mol),
        Float64(expansion_ratio), Float64(contraction_ratio),
        Float64(dp_frac_ox), Float64(dp_frac_fuel),
        Float64(Cd_ox), Float64(Cd_fuel),
        Int(n_elements), Int(n_swirl_slots),
        Float64(sleeve_t_mm), Float64(gap_min_mm), Float64(shell_t_min_mm),
        Float64(σ_y_Pa), Float64(safety_factor),
        Float64(recess_mm), Int(n_bolts), Float64(r_bolt_mm))
end

"""
    SwirlInjectorSizing

Coupled propulsion, hydraulic, structural, and geometric sizing for a
bi-propellant coaxial swirl injector head.
"""
struct SwirlInjectorSizing
    spec              :: SwirlInjectorSpec
    # Propulsion & mass flows
    Isp_s             :: Float64
    R_throat_mm       :: Float64
    R_chamber_mm      :: Float64
    m_dot_tot_kg_s    :: Float64
    m_dot_ox_kg_s     :: Float64
    m_dot_fuel_kg_s   :: Float64
    # Element geometry [mm]
    r_ox_mm           :: Float64     # inner LOX swirl chamber bore radius
    r_slot_mm         :: Float64     # tangential LOX swirl slot radius
    r_post_out_mm     :: Float64     # outer radius of solid LOX sleeve
    gap_fuel_mm       :: Float64     # radial width of coaxial fuel annulus
    r_fuel_out_mm     :: Float64     # outer radius of coaxial fuel annulus
    element_rings     :: Vector{Tuple{Float64, Int}}   # (ring_radius_mm, count)
    # Injector hydraulics & atomization KPIs
    dp_ox_Pa          :: Float64
    dp_fuel_Pa        :: Float64
    v_ox_m_s          :: Float64
    v_fuel_m_s        :: Float64
    J_mom_ratio       :: Float64     # momentum flux ratio (ρv²)_fuel / (ρv²)_ox
    swirl_number      :: Float64     # geometric swirl parameter S
    # Structural & manifold dimensions [mm]
    t_shell_mm        :: Float64     # dome & housing wall thickness (max of pressure + DFM)
    t_face_mm         :: Float64     # hot injection face thickness
    t_bulkhead_mm     :: Float64     # LOX / Fuel separator bulkhead thickness
    h_fuel_plenum_mm  :: Float64     # lower Fuel plenum height
    H_dome_mm         :: Float64     # upper LOX dome height
    h_swirl_cup_mm    :: Float64     # LOX swirl cup height protruding into LOX dome
    r_ox_inlet_mm     :: Float64     # axial LOX inlet bore radius
    r_fuel_inlet_mm   :: Float64     # radial Fuel inlet bore radius
    R_flange_mm       :: Float64     # outer mounting flange radius
    R_bolt_circle_mm  :: Float64     # mounting bolt circle radius
    t_flange_mm       :: Float64     # mounting flange thickness
end

function Base.show(io::IO, s::SwirlInjectorSizing)
    p = s.spec
    println(io, "SwirlInjectorSizing ($(p.n_elements) coaxial swirl elements, $(p.n_swirl_slots) slots/elem)")
    @printf(io, "  Engine     : F=%.1f kN  Pc=%.2f MPa  O/F=%.2f  Isp=%.0f s  R_c=%.1f mm\n",
            p.thrust_N/1e3, p.p_c_Pa/1e6, p.OF_ratio, s.Isp_s, s.R_chamber_mm)
    @printf(io, "  Mass flow  : total=%.2f kg/s  (LOX=%.2f kg/s, Fuel=%.2f kg/s)\n",
            s.m_dot_tot_kg_s, s.m_dot_ox_kg_s, s.m_dot_fuel_kg_s)
    @printf(io, "  Element    : r_ox=%.2f mm  r_slot=%.2f mm  sleeve=%.2f mm  gap_fuel=%.2f mm  r_out=%.2f mm\n",
            s.r_ox_mm, s.r_slot_mm, p.sleeve_t_mm, s.gap_fuel_mm, s.r_fuel_out_mm)
    @printf(io, "  Hydraulics : ΔP_ox=%.0f kPa (%.0f%% Pc)  ΔP_fuel=%.0f kPa (%.0f%% Pc)\n",
            s.dp_ox_Pa/1e3, 100*s.dp_ox_Pa/p.p_c_Pa, s.dp_fuel_Pa/1e3, 100*s.dp_fuel_Pa/p.p_c_Pa)
    @printf(io, "  Spray KPIs : v_ox=%.1f m/s  v_fuel=%.1f m/s  J=%.2f  Swirl S=%.2f\n",
            s.v_ox_m_s, s.v_fuel_m_s, s.J_mom_ratio, s.swirl_number)
    @printf(io, "  Structure  : t_shell=%.1f mm  t_bulkhead=%.1f mm  H_dome=%.1f mm  R_flange=%.1f mm\n",
            s.t_shell_mm, s.t_bulkhead_mm, s.H_dome_mm, s.R_flange_mm)
end

# ─────────────────────────────────────────────────────────────
# 2. COUPLED PROPULSION + HYDRAULIC + STRUCTURAL SIZING
# ─────────────────────────────────────────────────────────────

"""
    size_swirl_injector(spec::SwirlInjectorSpec; verbose=true) → SwirlInjectorSizing

Derive all injector head dimensions directly from thrust, chamber pressure,
propellant properties, stiffness ratios, structural stress, and DFM minimums.
"""
function size_swirl_injector(spec::SwirlInjectorSpec; verbose::Bool = true)
    # 1. Rocket chamber sizing from compressible_flow.jl
    noz = nozzle_size(spec.thrust_N, spec.p_c_Pa;
                      γ               = spec.γ_gas,
                      T_c             = spec.T_c_K,
                      M_mol           = spec.M_mol,
                      expansion_ratio = spec.expansion_ratio)
    R_t_mm = noz.R_t * 1e3
    R_c_mm = R_t_mm * sqrt(spec.contraction_ratio)

    # Propellant mass flows
    m_dot_tot  = spec.thrust_N / (noz.Isp * g0)
    m_dot_ox   = m_dot_tot * (spec.OF_ratio / (1.0 + spec.OF_ratio))
    m_dot_fuel = m_dot_tot - m_dot_ox

    m_ox_el   = m_dot_ox   / spec.n_elements
    m_fuel_el = m_dot_fuel / spec.n_elements

    # 2. Inner LOX swirl post & tangential slots (orifice equation)
    dp_ox_target = spec.dp_frac_ox * spec.p_c_Pa
    A_ox_m2 = m_ox_el / (spec.Cd_ox * sqrt(2.0 * spec.fluid_ox.ρ * dp_ox_target))
    r_ox_mm = max(sqrt(A_ox_m2 / π) * 1e3, 2.0)
    A_ox_actual = π * (r_ox_mm * 1e-3)^2
    dp_ox_Pa = (m_ox_el / (spec.Cd_ox * A_ox_actual))^2 / (2.0 * spec.fluid_ox.ρ)
    v_ox = m_ox_el / (spec.fluid_ox.ρ * A_ox_actual)

    # Tangential swirl slots: total slot area ≈ 0.85 × A_ox for strong swirl
    A_slot_each = 0.85 * A_ox_actual / spec.n_swirl_slots
    r_slot_mm = clamp(sqrt(A_slot_each / π) * 1e3, 1.1, 0.58 * r_ox_mm)
    # Geometric swirl number S = (r_swirl_arm * r_ox) / (n_slots * r_slot^2)
    r_arm_mm = max(r_ox_mm - r_slot_mm, 0.5)
    swirl_S  = (r_arm_mm * r_ox_mm) / (spec.n_swirl_slots * r_slot_mm^2)

    # 3. Outer coaxial fuel annulus (with DFM minimum gap floor)
    r_post_out_mm = r_ox_mm + spec.sleeve_t_mm
    dp_fuel_target = spec.dp_frac_fuel * spec.p_c_Pa
    A_fuel_target = m_fuel_el / (spec.Cd_fuel * sqrt(2.0 * spec.fluid_fuel.ρ * dp_fuel_target))
    r_fuel_out_hyd = sqrt((r_post_out_mm * 1e-3)^2 + A_fuel_target / π) * 1e3
    gap_fuel_mm    = max(r_fuel_out_hyd - r_post_out_mm, spec.gap_min_mm)
    r_fuel_out_mm  = r_post_out_mm + gap_fuel_mm
    A_fuel_actual  = π * ((r_fuel_out_mm * 1e-3)^2 - (r_post_out_mm * 1e-3)^2)
    dp_fuel_Pa     = (m_fuel_el / (spec.Cd_fuel * A_fuel_actual))^2 / (2.0 * spec.fluid_fuel.ρ)
    v_fuel         = m_fuel_el / (spec.fluid_fuel.ρ * A_fuel_actual)

    J_mom = (spec.fluid_fuel.ρ * v_fuel^2) / (spec.fluid_ox.ρ * v_ox^2)

    # 4. Concentric element ring layout (ensure sufficient chamber radius for clean packing)
    min_pitch = 2.0 * r_fuel_out_mm + 4.0
    if spec.n_elements == 7
        r_ring1 = max(min_pitch, 0.56 * R_c_mm)
        R_c_eff = max(R_c_mm, r_ring1 + r_fuel_out_mm + 4.5)
        rings = [(0.0, 1), (r_ring1, 6)]
    else # 19 = 1 + 6 + 12
        r_ring1 = min_pitch
        r_ring2 = 2.0 * min_pitch
        R_c_eff = max(R_c_mm, r_ring2 + r_fuel_out_mm + 4.5)
        rings = [(0.0, 1), (r_ring1, 6), (r_ring2, 12)]
    end

    # 5. Structural pressure vessel & manifold sizing
    p_feed_max = spec.p_c_Pa + max(dp_ox_Pa, dp_fuel_Pa)
    σ_allow = spec.σ_y_Pa / spec.safety_factor
    # Cylindrical wall stress (Lamé) + DFM floor
    t_lame_mm = R_c_eff * (sqrt((σ_allow + p_feed_max) / (σ_allow - p_feed_max)) - 1.0)
    t_shell_mm    = max(t_lame_mm, spec.shell_t_min_mm)
    t_face_mm     = max(spec.recess_mm + 3.0, 4.5)
    t_bulkhead_mm = max(1.25 * t_shell_mm, 4.2)
    h_swirl_cup   = max(2.8 * r_slot_mm + 2.5, 6.5)

    # Feed port sizing (moderate inlet manifold velocities ~8–10 m/s for compact rocket feeds)
    Q_ox_m3s   = m_dot_ox   / spec.fluid_ox.ρ
    Q_fuel_m3s = m_dot_fuel / spec.fluid_fuel.ρ
    r_ox_in_mm   = clamp(nozzle_radius(Q_ox_m3s;   v_target=9.0) * 1e3, 6.0, 0.42 * R_c_eff)
    r_fuel_in_mm = clamp(nozzle_radius(Q_fuel_m3s; v_target=8.0) * 1e3, 5.0, 0.35 * R_c_eff)

    h_fuel_plenum = max(2.2 * r_fuel_in_mm + 2.0, 12.0)
    H_dome_mm     = max(0.70 * R_c_eff, h_swirl_cup + 10.0)

    # Mounting bolt flange
    R_outer_cyl   = R_c_eff + t_shell_mm
    R_bolt_circle = R_outer_cyl + spec.r_bolt_mm + 4.0
    R_flange_mm   = R_bolt_circle + spec.r_bolt_mm + 4.5
    t_flange_mm   = max(1.6 * t_shell_mm, 6.5)

    sizing = SwirlInjectorSizing(
        spec,
        noz.Isp, R_t_mm, R_c_eff, m_dot_tot, m_dot_ox, m_dot_fuel,
        r_ox_mm, r_slot_mm, r_post_out_mm, gap_fuel_mm, r_fuel_out_mm, rings,
        dp_ox_Pa, dp_fuel_Pa, v_ox, v_fuel, J_mom, swirl_S,
        t_shell_mm, t_face_mm, t_bulkhead_mm, h_fuel_plenum, H_dome_mm, h_swirl_cup,
        r_ox_in_mm, r_fuel_in_mm, R_flange_mm, R_bolt_circle, t_flange_mm)
    verbose && println(sizing)
    sizing
end

# ─────────────────────────────────────────────────────────────
# 3. PGA + LATTICE + SPARSEGRID GEOMETRY BUILDER
# ─────────────────────────────────────────────────────────────

"""
    SwirlInjectorModel

Voxelized bi-propellant coaxial swirl injector head returned by `build_swirl_injector`.
"""
struct SwirlInjectorModel
    sizing           :: SwirlInjectorSizing
    resolution_mm    :: Float32
    solid            :: SparseGrid
    element_centers  :: Vector{Vec3}
    bolt_centers     :: Vector{Vec3}
    # Probe points for 3D topological verification / CFD BCs
    ox_inlet_pt      :: Vec3
    fuel_inlet_pt    :: Vec3
    chamber_probe_pt :: Vec3
end

# Compute all coaxial element centers in XY using PGA `radial_copies` around Z axis.
function _pga_element_centers(s::SwirlInjectorSizing)
    pts = Vec3[]
    z_axis = pga_zaxis()
    for (r_ring, n_elem) in s.element_rings
        if r_ring <= 1e-6 || n_elem == 1
            push!(pts, Vec3(0f0, 0f0, 0f0))
        else
            # radial_copies returns p + (n-1) rotated copies spaced by 2π/n
            ring_pts = radial_copies(Vec3(Float32(r_ring), 0f0, 0f0), n_elem - 1, z_axis...)
            append!(pts, ring_pts)
        end
    end
    pts
end

"""
    build_swirl_injector(sizing::SwirlInjectorSizing; resolution=0.45f0,
                         add_dome_truss=true, verbose=true) → SwirlInjectorModel

Construct the 3D coaxial swirl injector head in `SparseGrid`:
1. Places all coaxial elements and mounting bolt holes via PGA `radial_copies`.
2. Builds the pressure housing (ellipsoidal LOX dome + lower Fuel manifold +
   axial LOX feed port + radial Fuel feed port + chamber bolt flange).
3. Adds solid coaxial LOX post sleeves bridging the Fuel plenum & bulkhead,
   plus an internal `Lattice` structural dome truss.
4. Carves the internal LOX plenum, Fuel plenum, recessed LOX swirl chambers,
   GA-rotated tangential swirl inlet slots (`Lattice`), coaxial Fuel annuli,
   and PGA-placed bolt holes.
"""
function build_swirl_injector(s::SwirlInjectorSizing;
                              resolution::Real = 0.45f0,
                              add_dome_truss::Bool = true,
                              verbose::Bool = true)
    res     = Float32(resolution)
    p       = s.spec
    R_c     = Float32(s.R_chamber_mm)
    t_sh    = Float32(s.t_shell_mm)
    t_face  = Float32(s.t_face_mm)
    t_bulk  = Float32(s.t_bulkhead_mm)
    h_fuel  = Float32(s.h_fuel_plenum_mm)
    H_dome  = Float32(s.H_dome_mm)
    h_cup   = Float32(s.h_swirl_cup_mm)
    recess  = Float32(p.recess_mm)

    r_ox       = Float32(s.r_ox_mm)
    r_slot     = Float32(s.r_slot_mm)
    r_post_out = Float32(s.r_post_out_mm)
    r_fuel_out = Float32(s.r_fuel_out_mm)
    r_ox_in    = Float32(s.r_ox_inlet_mm)
    r_fuel_in  = Float32(s.r_fuel_inlet_mm)
    R_flange   = Float32(s.R_flange_mm)
    R_bolt     = Float32(s.R_bolt_circle_mm)
    t_flange   = Float32(s.t_flange_mm)
    r_bolt     = Float32(p.r_bolt_mm)

    # Z coordinates (z = 0 is the hot injection face facing combustion chamber at z < 0)
    z_fuel_lo  = t_face
    z_fuel_hi  = z_fuel_lo + h_fuel
    z_bulk_hi  = z_fuel_hi + t_bulk
    z_dome_top = z_bulk_hi + H_dome
    L_noz      = 12.0f0
    z_ox_top   = z_dome_top + L_noz
    z_fuel_mid = 0.5f0 * (z_fuel_lo + z_fuel_hi)
    x_fuel_end = R_c + t_sh + L_noz + 4.0f0

    # PGA placement of coaxial elements & mounting bolts
    elem_centers = _pga_element_centers(s)
    bolt_centers = radial_copies(Vec3(R_bolt, 0f0, 0f0), p.n_bolts - 1, pga_zaxis()...)

    # Probe points for 3D flood-fill verification
    ox_inlet_pt      = Vec3(0f0, 0f0, z_ox_top - 2f0 * res)
    fuel_inlet_pt    = Vec3(x_fuel_end - 2f0 * res, 0f0, z_fuel_mid)
    chamber_probe_pt = Vec3(0f0, 0f0, -3f0 * res)

    # Bounding box
    flange_ox_r   = r_ox_in + t_sh + 5.0f0
    flange_fuel_r = r_fuel_in + t_sh + 4.5f0
    pad = t_sh + 6f0 * res
    x_lo = -(R_flange + pad)
    x_hi = max(R_flange + pad, x_fuel_end + pad)
    y_ext = max(R_flange + pad, flange_fuel_r + pad)
    z_lo = -max(5f0 * res, 2.5f0)
    z_hi = z_ox_top + pad

    t0 = time()
    dom = make_grid(Vec3(x_lo, -y_ext, z_lo), Vec3(x_hi, y_ext, z_hi), res; bg_value = 10f0 * res)
    verbose && println("\n=== build_swirl_injector ($(p.n_elements) elem, $(p.n_swirl_slots) slots, res=$(res) mm) ===")
    verbose && println("  Domain : $(dom.dims[1])×$(dom.dims[2])×$(dom.dims[3]) voxels  (PGA elems=$(length(elem_centers)), bolts=$(length(bolt_centers)))")

    # ── 1. Outer solid housing body (cylinder + ellipsoidal dome + bolt flange + feed necks)
    R_outer = R_c + t_sh
    H_dome_out = H_dome + t_sh
    flange_port_t = max(t_sh * 1.2f0, 3.5f0)

    function outer_body_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)

        # Main lower cylinder from z=0 to z=z_bulk_hi
        d_cyl = max(r - R_outer, max(-z, z - z_bulk_hi))

        # Ellipsoidal upper LOX dome above z_bulk_hi
        dz = (z - z_bulk_hi)
        # Approximate Euclidean SDF of half-ellipsoid (R_outer, R_outer, H_dome_out)
        k0 = sqrt((r / R_outer)^2 + (max(dz, 0f0) / H_dome_out)^2)
        k1 = sqrt((r / R_outer^2)^2 + (max(dz, 0f0) / H_dome_out^2)^2)
        d_ell = k1 > 1f-8 ? k0 * (k0 - 1f0) / k1 : -min(R_outer, H_dome_out)
        d_dome = max(d_ell, -dz)

        d_main = min(d_cyl, d_dome)

        # Bottom mounting bolt flange (z ∈ [0, t_flange], R_flange)
        d_flange = max(r - R_flange, max(-z, z - t_flange))
        d_main = _smin(d_main, d_flange, 2.5f0)

        # Axial LOX feed pipe + top flange
        d_ox_neck = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_dome_top - 3f0),
                                     Vec3(0f0, 0f0, z_ox_top), r_ox_in + t_sh, r_ox_in + t_sh)
        d_ox_flg  = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_ox_top - flange_port_t),
                                     Vec3(0f0, 0f0, z_ox_top), flange_ox_r, flange_ox_r)
        d_main = _smin(d_main, min(d_ox_neck, d_ox_flg), 2.5f0)

        # Radial Fuel feed pipe (+X at z = z_fuel_mid) + side flange
        d_fu_neck = _sdf_capped_cone(pt, Vec3(R_c - 2f0, 0f0, z_fuel_mid),
                                     Vec3(x_fuel_end, 0f0, z_fuel_mid), r_fuel_in + t_sh, r_fuel_in + t_sh)
        d_fu_flg  = _sdf_capped_cone(pt, Vec3(x_fuel_end - flange_port_t, 0f0, z_fuel_mid),
                                     Vec3(x_fuel_end, 0f0, z_fuel_mid), flange_fuel_r, flange_fuel_r)
        _smin(d_main, min(d_fu_neck, d_fu_flg), 2.5f0)
    end

    solid_grid = voxelize_on(outer_body_sdf, dom; verbose=false)

    # ── 2. Carve Upper LOX Dome Plenum + Axial LOX Inlet Bore
    overshoot = t_sh + 5f0 * res
    function lox_plenum_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        dz = z - z_bulk_hi
        k0 = sqrt((r / R_c)^2 + (max(dz, 0f0) / H_dome)^2)
        k1 = sqrt((r / R_c^2)^2 + (max(dz, 0f0) / H_dome^2)^2)
        d_ell = k1 > 1f-8 ? k0 * (k0 - 1f0) / k1 : -min(R_c, H_dome)
        d_cav = max(d_ell, -dz)
        d_inlet = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_dome_top - 4f0),
                                   Vec3(0f0, 0f0, z_ox_top + overshoot), r_ox_in, r_ox_in)
        _smin(d_cav, d_inlet, 2.0f0)
    end
    lox_cav_grid = voxelize_on(lox_plenum_sdf, dom; verbose=false)
    sparse_subtract!(solid_grid, lox_cav_grid)

    # ── 3. Carve Lower Fuel Plenum + Radial Fuel Inlet Bore
    function fuel_plenum_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        d_cav = max(r - R_c, max(z_fuel_lo - z, z - z_fuel_hi))
        d_inlet = _sdf_capped_cone(pt, Vec3(R_c - 3f0, 0f0, z_fuel_mid),
                                   Vec3(x_fuel_end + overshoot, 0f0, z_fuel_mid), r_fuel_in, r_fuel_in)
        _smin(d_cav, d_inlet, 2.0f0)
    end
    fuel_cav_grid = voxelize_on(fuel_plenum_sdf, dom; verbose=false)
    sparse_subtract!(solid_grid, fuel_cav_grid)

    # ── 4. Add Solid Coaxial LOX Post Sleeves + Internal Dome Structural Lattice
    # Each solid sleeve spans from z = recess (inside face plate) through the
    # Fuel plenum and bulkhead up into the LOX dome (capped swirl cup!).
    post_lat = Lattice()
    z_cup_top = z_bulk_hi + h_cup
    for c in elem_centers
        add_beam!(post_lat,
                  Vec3(c[1], c[2], recess),
                  Vec3(c[1], c[2], z_cup_top),
                  r_post_out, r_post_out; round_caps=false)
    end

    # Optional internal Lattice structural truss connecting bulkhead to LOX dome wall
    if add_dome_truss && length(s.element_rings) >= 2
        r_truss_base = Float32(s.element_rings[2][1])
        # Place 6 dome ribs rotated halfway between outer ring elements using GA Rotor
        n_ribs = 6
        z_plane = Bivec3(1f0, 0f0, 0f0)
        r_rib = max(1.6f0, 0.5f0 * t_sh)
        for k in 0:(n_ribs - 1)
            θ = Float32((k + 0.5) * 2π / n_ribs)
            R_rot = make_rotor(z_plane, θ)
            p_base = apply_rotor(R_rot, Vec3(0.85f0 * R_c, 0f0, z_bulk_hi - 0.5f0))
            p_mid  = apply_rotor(R_rot, Vec3(0.55f0 * R_c, 0f0, z_bulk_hi + 0.72f0 * H_dome))
            p_apex = apply_rotor(R_rot, Vec3(r_ox_in + 2.5f0, 0f0, z_dome_top - 1.5f0))
            p_hub  = apply_rotor(R_rot, Vec3(0.42f0 * r_truss_base, 0f0, z_bulk_hi + 0.35f0 * H_dome))
            add_beam!(post_lat, p_base, p_mid,  r_rib, r_rib * 0.9f0)
            add_beam!(post_lat, p_mid,  p_apex, r_rib * 0.9f0, r_rib * 0.8f0)
            add_beam!(post_lat, p_mid,  p_hub,  r_rib * 0.75f0, r_rib * 0.75f0)
        end
    end

    posts_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(posts_grid, post_lat)
    # Clip truss/sleeves cleanly to outer housing so nothing pokes outside dome
    outer_clip = voxelize_on(outer_body_sdf, dom; verbose=false)
    sparse_intersect!(posts_grid, outer_clip)
    sparse_union!(solid_grid, posts_grid)

    # ── 5. Carve Coaxial Fuel Annuli (through hot face plate ONLY, around each sleeve)
    # Fuel flows from z_fuel_lo down to z=0 inside annulus [r_post_out, r_fuel_out].
    # Subtract the solid sleeve core from the fuel bore lattice first so the LOX
    # sleeve stays 100% intact!
    fuel_bore_lat = Lattice()
    sleeve_protect_lat = Lattice()
    for c in elem_centers
        add_beam!(fuel_bore_lat,
                  Vec3(c[1], c[2], -overshoot),
                  Vec3(c[1], c[2], z_fuel_lo + 1.5f0),
                  r_fuel_out, r_fuel_out; round_caps=false)
        add_beam!(sleeve_protect_lat,
                  Vec3(c[1], c[2], recess),
                  Vec3(c[1], c[2], z_cup_top),
                  r_post_out, r_post_out; round_caps=false)
    end
    fuel_bores_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(fuel_bores_grid, fuel_bore_lat)
    sleeve_prot_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(sleeve_prot_grid, sleeve_protect_lat)
    sparse_subtract!(fuel_bores_grid, sleeve_prot_grid)
    sparse_subtract!(solid_grid, fuel_bores_grid)

    # ── 6. Carve Inner LOX Swirl Chambers + GA-Rotated Tangential Swirl Slots
    lox_passage_lat = Lattice()
    z_plane = Bivec3(1f0, 0f0, 0f0)
    t_cup_cap = max(1.6f0, 0.85f0 * Float32(p.sleeve_t_mm))
    z_bore_top = z_cup_top - t_cup_cap
    z_slot = z_bulk_hi + 0.5f0 * (z_bore_top - z_bulk_hi)
    r_tang_offset = max(r_ox - r_slot, 0.4f0)

    for c in elem_centers
        # Axial hollow swirl bore open to chamber (z < 0), closed at top cap (z_bore_top)
        add_beam!(lox_passage_lat,
                  Vec3(c[1], c[2], -overshoot),
                  Vec3(c[1], c[2], z_bore_top),
                  r_ox, r_ox; round_caps=false)

        # Tangential swirl inlet slots rotated around element's local Z-axis via GA Rotor
        for k in 0:(p.n_swirl_slots - 1)
            θ = Float32(k * 2π / p.n_swirl_slots)
            R_rot = make_rotor(z_plane, θ)
            # Local tangent vector along +Y at radial offset X = r_tang_offset
            p_in_local  = Vec3(r_tang_offset, -0.35f0 * r_ox, 0f0)
            p_out_local = Vec3(r_tang_offset,  r_post_out + 2.5f0, 0f0)
            p_in  = Vec3(c[1], c[2], z_slot) + apply_rotor(R_rot, p_in_local)
            p_out = Vec3(c[1], c[2], z_slot) + apply_rotor(R_rot, p_out_local)
            add_beam!(lox_passage_lat, p_in, p_out, r_slot, r_slot; round_caps=true)
        end
    end
    lox_pass_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(lox_pass_grid, lox_passage_lat)
    sparse_subtract!(solid_grid, lox_pass_grid)

    # ── 7. Carve Chamber Mounting Bolt Holes (placed via PGA radial_copies)
    bolt_lat = Lattice()
    for b in bolt_centers
        add_beam!(bolt_lat,
                  Vec3(b[1], b[2], -overshoot),
                  Vec3(b[1], b[2], t_flange + overshoot),
                  r_bolt, r_bolt; round_caps=false)
    end
    bolts_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(bolts_grid, bolt_lat)
    sparse_subtract!(solid_grid, bolts_grid)

    sparse_compact!(solid_grid; min_abs = 2.5f0 * res)

    if verbose
        vol_cm3 = sparse_volume_mm3(solid_grid) * 1e-3
        @printf("  Solid  : %s\n", string(solid_grid))
        @printf("  Mass   : %.1f cm³ (Inconel 718 ≈ %.0f g, CuCrZr ≈ %.0f g)  built in %.2fs\n",
                vol_cm3, vol_cm3 * 8.19, vol_cm3 * 8.9, time() - t0)
    end

    SwirlInjectorModel(
        s, res, solid_grid, elem_centers, bolt_centers,
        ox_inlet_pt, fuel_inlet_pt, chamber_probe_pt)
end

# ─────────────────────────────────────────────────────────────
# 4. ROCKET-SAFETY 3D TOPOLOGICAL VERIFICATION
# ─────────────────────────────────────────────────────────────

"""
    verify_injector_integrity(model::SwirlInjectorModel; verbose=true) → NamedTuple

Run 3D voxel flood-fills on `model.solid` to verify all rocket injector safety invariants:
1. `ox_reaches_chamber`   : LOX inlet flows through swirl slots & posts to the chamber (`z < 0`).
2. `fuel_reaches_chamber` : Fuel inlet flows through coaxial annuli to the chamber (`z < 0`).
3. `zero_internal_cross_leak` : Above the hot face (`z ≥ recess`), LOX plenum and
   Fuel plenum are strictly isolated — ZERO internal propellant mixing!
"""
function verify_injector_integrity(model::SwirlInjectorModel; verbose::Bool = true)
    g = model.solid
    s = model.sizing
    nx, ny, nz = g.dims
    res = model.resolution_mm

    z_bulk_hi  = Float32(s.t_face_mm + s.h_fuel_plenum_mm + s.t_bulkhead_mm)
    z_ox_cap   = z_bulk_hi + Float32(s.H_dome_mm) + 12.0f0 - 1.5f0 * res
    x_fuel_cap = Float32(s.R_chamber_mm + s.t_shell_mm) + 16.0f0 - 1.5f0 * res
    z_plug     = Float32(s.spec.recess_mm) + 0.5f0 * res   # plug hot face for internal leak test
    R_plug     = Float32(s.R_chamber_mm + s.t_shell_mm) + 18.0f0

    ox_idx   = _world_to_idx(g, model.ox_inlet_pt)
    fuel_idx = _world_to_idx(g, model.fuel_inlet_pt)
    ch_idx   = _world_to_idx(g, model.chamber_probe_pt)

    function bfs_region(start_idx::NTuple{3,Int}, z_min_bound::Float32)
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
                zg = g.zs[kk]; xg = g.xs[ii]; yg = g.ys[jj]
                (zg >= z_min_bound && zg <= z_ox_cap) || continue
                (xg <= x_fuel_cap && abs(xg) <= R_plug && abs(yg) <= R_plug) || continue
                g[ii, jj, kk] >= 0f0 || continue
                @inbounds visited[ii, jj, kk] = true
                push!(queue, (ii, jj, kk))
            end
        end
        (visited, length(queue))
    end

    # Pass A: plug hot face (z >= z_plug) — LOX and Fuel MUST be strictly disjoint!
    vis_ox_int,   n_ox_int   = bfs_region(ox_idx,   z_plug)
    vis_fuel_int, n_fuel_int = bfs_region(fuel_idx, z_plug)
    zero_cross_leak = !vis_ox_int[fuel_idx...] && !vis_fuel_int[ox_idx...]

    # Pass B: open hot face (z >= chamber probe) — BOTH must reach chamber!
    z_open = model.chamber_probe_pt[3] - res
    vis_ox_open,   _ = bfs_region(ox_idx,   z_open)
    vis_fuel_open, _ = bfs_region(fuel_idx, z_open)
    ox_to_chamber   = vis_ox_open[ch_idx...]
    fuel_to_chamber = vis_fuel_open[ch_idx...]

    if verbose
        println("\n=== Injector Topological Safety Verification (3D flood-fill) ===")
        println("  LOX  inlet → chamber     : $(ox_to_chamber   ? "PASS" : "FAIL")  (internal=$(n_ox_int) vox)")
        println("  Fuel inlet → chamber     : $(fuel_to_chamber ? "PASS" : "FAIL")  (internal=$(n_fuel_int) vox)")
        println("  Internal LOX ↔ Fuel seal : $(zero_cross_leak ? "PASS (ZERO CROSS-LEAK)" : "FAIL (CROSS-LEAK!)")")
    end

    (ox_reaches_chamber       = ox_to_chamber,
     fuel_reaches_chamber     = fuel_to_chamber,
     zero_internal_cross_leak = zero_cross_leak,
     ox_internal_voxels       = n_ox_int,
     fuel_internal_voxels     = n_fuel_int)
end

# ─────────────────────────────────────────────────────────────
# 5. EXPORT HELPER (FULL PART + SECTION CUTAWAY)
# ─────────────────────────────────────────────────────────────

"""
    export_swirl_injector(model::SwirlInjectorModel; prefix="swirl_injector",
                          output_dir="output", formats=(:stl,), cutaway=true)

Export the complete injector head and optionally a Y < 0 longitudinal cutaway
revealing the stacked LOX/Fuel plenums, dome truss, tangential swirl slots,
and coaxial sleeves.
"""
function export_swirl_injector(model::SwirlInjectorModel;
                               prefix::String = "swirl_injector",
                               output_dir::String = "output",
                               formats = (:stl,),
                               cutaway::Bool = true)
    mkpath(output_dir)
    base = joinpath(output_dir, prefix)
    stats_full = export_mesh(model.solid, base; formats=formats)

    stats_cut = nothing
    if cutaway
        cut_mask = voxelize_on(pt -> pt[2], model.solid; verbose=false)  # remove y < 0
        cut_grid = sparse_subtract(model.solid, cut_mask)
        stats_cut = export_mesh(cut_grid, base * "_cutaway"; formats=formats)
    end
    (full = stats_full, cutaway = stats_cut)
end
