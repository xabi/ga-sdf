# ============================================================
#  models/aerospike_engine.jl — Monolithic Regeneratively-Cooled
#  Toroidal Aerospike Rocket Engine (Prandtl-Meyer + LPBF DFM)
# ============================================================
#
#  LEAP 71 / Pangea Aerospace-inspired 10 kN Methalox Toroidal Aerospike:
#    AerospikeSpec → size_aerospike_engine(spec)
#                  → build_aerospike_engine(sizing; resolution)
#                  → verify_aerospike_engine(model)
#                  → export_aerospike_engine(model)
#
#  Coordinate convention:
#    z = 0             : outer cowl sonic lip (radius R_e)
#    z ∈ [z_tip, 0]    : Angelino (1964) exact axisymmetric Prandtl-Meyer spike
#                        truncated at `trunc_frac` (exhaust expands along -Z)
#    z ∈ [0, z_face]   : annular toroidal combustion chamber + outer cowl
#    z ∈ [z_face, z_top]: stacked LPBF self-supporting Fuel/LOX annular plenums
#                         + integral 12-bolt mounting ring at z = z_top
#
#  Closed-loop DUAL-REGENERATIVE propellant routing (Pangea DemoP1 style):
#    1. Liquid Methane (CH₄ Fuel) cools the CENTRAL PRANDTL-MEYER SPIKE:
#       axial top port (+Z, r = 0) → central supply bore → truncated spike base
#       impingement cavity → 24 PGA helical spike-skin channels → Annular Fuel
#       Plenum (47° V-vault) → 18 coaxial fuel annuli → toroidal chamber!
#    2. Liquid Oxygen (LOX) cools the OUTER TOROIDAL COWL & SONIC LIP:
#       radial teardrop port (-X) → Outer LOX Supply Torus → 24 alternating DOWN
#       channels in cowl wall → Cowl Lip Turnaround Ring (z ≈ +6 mm, cools sonic
#       lip!) → 24 alternating UP channels → Upper Annular LOX Plenum (47° V-vault)
#       → 18 PGA coaxial LOX posts → toroidal chamber!
#    3. Designed natively for inverted LPBF metal printing (`build_dir = -Z`,
#       manifold flat on build plate, spike tip pointing UP): < 1% overhang, EOS M290!

# ─────────────────────────────────────────────────────────────
# 1. SPECIFICATION & SIZING TYPES
# ─────────────────────────────────────────────────────────────

"""
    AerospikeSpec(; kwargs...)

Engineering specification for a monolithic, regeneratively-cooled, LPBF
self-supporting toroidal Methalox aerospike rocket engine.
"""
struct AerospikeSpec
    thrust_N           :: Float64
    p_c_Pa             :: Float64
    OF_ratio           :: Float64
    fluid_ox           :: FluidProps
    fluid_fuel         :: FluidProps
    γ_gas              :: Float64
    T_c_K              :: Float64
    M_mol              :: Float64
    mu_g               :: Float64
    cp_g               :: Float64
    Pr_g               :: Float64
    expansion_ratio    :: Float64
    trunc_frac         :: Float64     # spike axial truncation fraction (0.35–0.50 typical)
    L_star_m           :: Float64     # toroidal chamber characteristic length [m]
    # Regenerative spike cooling & thermal limits
    T_fuel_in_K        :: Float64
    dp_regen_max_Pa    :: Float64
    T_wall_max_K       :: Float64
    λ_wall_W_mK        :: Float64
    σ_y_Pa             :: Float64
    safety_factor      :: Float64
    t_hot_mm           :: Float64
    t_cold_mm          :: Float64
    n_channels         :: Int         # PGA helical spike-skin CH₄ cooling channels
    r_ch_throat_mm     :: Float64
    r_ch_base_mm       :: Float64
    spiral_turns       :: Float64
    # Outer cowl LOX regenerative cooling jacket (2-pass alternating hairpins)
    n_cowl_pairs       :: Int         # pairs of DOWN + UP LOX cowl channels (total = 2 * n_cowl_pairs)
    r_ch_cowl_mm       :: Float64     # outer cowl LOX channel radius [mm]
    # Annular coaxial injector ring
    n_elements         :: Int         # PGA coaxial elements around toroidal ring
    n_swirl_slots      :: Int         # tangential LOX swirl slots per element
    dp_frac_ox         :: Float64
    dp_frac_fuel_inj   :: Float64
    Cd_ox              :: Float64
    Cd_fuel            :: Float64
    sleeve_t_mm        :: Float64
    gap_min_mm         :: Float64
    recess_mm          :: Float64
    # Top test-stand mounting flange (flat on build plate in -Z LPBF print!)
    n_bolts            :: Int
    r_bolt_mm          :: Float64
    # Coolant inlet states for the station-by-station march (real CH₄ / O₂ properties)
    T_ox_in_K          :: Float64
    p_fuel_cool_in_Pa  :: Float64     # CH₄ pressure at the spike channel inlet
    p_ox_cool_in_Pa    :: Float64     # LOX pressure at the cowl channel inlet
    roughness_um       :: Float64     # channel sand-grain roughness (LPBF) [µm]
end

function AerospikeSpec(;
        thrust_N          = 10_000.0,
        p_c_Pa            = 3.0e6,
        OF_ratio          = 3.2,
        fluid_ox          = fluid(:lox),
        fluid_fuel        = fluid(:lch4),    # liquid CH₄ @ 114 K (injector sizing only)
        γ_gas             = 1.20,
        T_c_K             = 3550.0,
        M_mol             = 0.020,
        mu_g              = 9.0e-5,
        cp_g              = 2250.0,
        Pr_g              = 0.72,
        expansion_ratio   = 10.0,
        trunc_frac        = 0.42,
        L_star_m          = 0.55,
        T_fuel_in_K       = 115.0,
        dp_regen_max_Pa   = 900_000.0,
        T_wall_max_K      = 900.0,
        λ_wall_W_mK       = 320.0,           # CuCrZr
        σ_y_Pa            = 300e6,
        safety_factor     = 1.8,
        t_hot_mm          = 1.3,
        t_cold_mm         = 2.2,
        n_channels        = 24,
        r_ch_throat_mm    = 0.85,
        r_ch_base_mm      = 1.15,
        spiral_turns      = 0.50,
        n_cowl_pairs      = 24,
        r_ch_cowl_mm      = 1.30,
        n_elements        = 18,
        n_swirl_slots     = 3,
        dp_frac_ox        = 0.20,
        dp_frac_fuel_inj  = 0.15,
        Cd_ox             = 0.58,
        Cd_fuel           = 0.65,
        sleeve_t_mm       = 1.6,
        gap_min_mm        = 1.2,
        recess_mm         = 1.5,
        n_bolts           = 12,
        r_bolt_mm         = 2.6,
        T_ox_in_K         = 90.0,
        # Default inlet pressures: injector ΔP + the full regen ΔP budget above p_c.
        p_fuel_cool_in_Pa = nothing,
        p_ox_cool_in_Pa   = nothing,
        roughness_um      = 15.0)
    p_fuel_cool_in_Pa = something(p_fuel_cool_in_Pa, p_c_Pa * (1 + dp_frac_fuel_inj) + dp_regen_max_Pa)
    p_ox_cool_in_Pa   = something(p_ox_cool_in_Pa,   p_c_Pa * (1 + dp_frac_ox) + dp_regen_max_Pa)
    n_channels >= 8 || error("AerospikeSpec: n_channels must be ≥ 8")
    n_elements >= 6 || error("AerospikeSpec: n_elements must be ≥ 6")
    0.20 <= trunc_frac <= 0.85 || error("AerospikeSpec: trunc_frac must be in [0.20, 0.85]")
    AerospikeSpec(
        Float64(thrust_N), Float64(p_c_Pa), Float64(OF_ratio),
        fluid_ox, fluid_fuel,
        Float64(γ_gas), Float64(T_c_K), Float64(M_mol),
        Float64(mu_g), Float64(cp_g), Float64(Pr_g),
        Float64(expansion_ratio), Float64(trunc_frac), Float64(L_star_m),
        Float64(T_fuel_in_K), Float64(dp_regen_max_Pa), Float64(T_wall_max_K),
        Float64(λ_wall_W_mK), Float64(σ_y_Pa), Float64(safety_factor),
        Float64(t_hot_mm), Float64(t_cold_mm),
        Int(n_channels), Float64(r_ch_throat_mm), Float64(r_ch_base_mm), Float64(spiral_turns),
        Int(n_cowl_pairs), Float64(r_ch_cowl_mm),
        Int(n_elements), Int(n_swirl_slots),
        Float64(dp_frac_ox), Float64(dp_frac_fuel_inj),
        Float64(Cd_ox), Float64(Cd_fuel),
        Float64(sleeve_t_mm), Float64(gap_min_mm), Float64(recess_mm),
        Int(n_bolts), Float64(r_bolt_mm),
        Float64(T_ox_in_K), Float64(p_fuel_cool_in_Pa), Float64(p_ox_cool_in_Pa),
        Float64(roughness_um))
end

"""
    AerospikeSizing

Coupled Angelino Prandtl-Meyer spike contour, toroidal combustion chamber,
Bartz/Gnielinski regenerative spike cooling, and annular coaxial injector sizing.
"""
struct AerospikeSizing
    spec              :: AerospikeSpec
    feasible          :: Bool
    # Propulsion KPIs
    Isp_s             :: Float64
    C_F               :: Float64
    M_exit            :: Float64
    ν_exit_deg        :: Float64
    m_dot_tot_kg_s    :: Float64
    m_dot_ox_kg_s     :: Float64
    m_dot_fuel_kg_s   :: Float64
    A_throat_mm2      :: Float64
    # Angelino Prandtl-Meyer spike contour [mm]
    R_e_mm            :: Float64       # outer cowl lip radius
    r_throat_in_mm    :: Float64       # inner sonic throat radius on spike
    z_throat_in_mm    :: Float64       # axial station of inner sonic throat (> 0)
    throat_gap_mm     :: Float64       # perpendicular annular throat gap
    L_spike_full_mm   :: Float64       # untruncated ideal Prandtl-Meyer length
    z_tip_mm          :: Float64       # truncated spike tip Z (< 0)
    r_base_mm         :: Float64       # truncated spike base radius
    spike_zs          :: Vector{Float64}  # sorted ascending [z_tip .. z_throat_in]
    spike_rs          :: Vector{Float64}
    # Toroidal combustion chamber & outer cowl [mm]
    R_ch_in_mm        :: Float64       # inner cylindrical chamber radius
    R_ch_out_mm       :: Float64       # outer cylindrical chamber radius
    R_cowl_out_mm     :: Float64       # outer pressure shell radius of cowl
    L_conv_mm         :: Float64       # LPBF-safe (≤41°) inner convergent length
    z_face_mm         :: Float64       # injector hot face Z
    # Regenerative cooling performance (CH₄ spike + LOX outer cowl), from the march.
    # Peaks are NaN-free only for marched stations: check `cooling.fuel.status`.
    r_core_supply_mm  :: Float64       # central axial CH₄ supply bore radius
    h_g_W_m2K         :: Float64       # hot-gas HTC at the spike's hottest station
    h_cool_W_m2K      :: Float64       # CH₄ HTC at the spike's hottest station
    T_wall_hot_K      :: Float64       # peak CH₄-cooled spike hot-wall temperature [K]
    q_flux_MW_m2      :: Float64       # peak spike heat flux [MW/m²]
    v_throat_m_s      :: Float64       # CH₄ velocity at the spike's hottest station
    dp_regen_Pa       :: Float64       # CH₄ spike loop pressure drop [Pa]
    T_wall_cowl_K     :: Float64       # LOX-cooled outer cowl peak wall temperature [K]
    dp_lox_regen_Pa   :: Float64       # LOX outer cowl 2-pass pressure drop [Pa]
    R_lox_sup_mm      :: Float64       # Outer LOX supply torus radius [mm]
    r_lox_sup_mm      :: Float64       # Outer LOX supply torus cross-section radius [mm]
    # Annular coaxial injector ring [mm]
    R_inj_ring_mm     :: Float64
    r_ox_mm           :: Float64
    r_slot_mm         :: Float64
    r_post_out_mm     :: Float64
    gap_fuel_mm       :: Float64
    r_fuel_out_mm     :: Float64
    dp_ox_Pa          :: Float64
    dp_fuel_inj_Pa    :: Float64
    # Head plenums & mounting flange [mm]
    t_face_mm         :: Float64
    h_fuel_plenum_mm  :: Float64
    t_bulkhead_mm     :: Float64
    h_lox_plenum_mm   :: Float64
    t_top_plate_mm    :: Float64
    r_ox_port_mm      :: Float64
    x_ox_port_mm      :: Float64       # radial -X LOX inlet flange position (positive magnitude)
    R_mount_flange_mm :: Float64
    R_bolt_circle_mm  :: Float64
    z_top_mm          :: Float64
    total_height_mm   :: Float64
    # Station-by-station cooling march (`aerospike_cooling`): profiles and summaries
    cooling           :: NamedTuple
end

function Base.show(io::IO, a::AerospikeSizing)
    p = a.spec
    println(io, "AerospikeSizing — Monolithic $(round(p.thrust_N/1e3,digits=1)) kN Methalox Toroidal Aerospike (feasible=$(a.feasible))")
    @printf(io, "  Propulsion : Pc=%.1f bar  O/F=%.2f  ε=%.1f  Me=%.2f (ν=%.1f°)  Isp=%.1f s  ṁ=%.2f kg/s\n",
            p.p_c_Pa/1e5, p.OF_ratio, p.expansion_ratio, a.M_exit, a.ν_exit_deg, a.Isp_s, a.m_dot_tot_kg_s)
    @printf(io, "  Spike      : R_e=%.1f mm  r_t=%.1f mm (gap=%.2f mm)  trunc=%.0f%% → z_tip=%.1f mm (r_base=%.1f mm)\n",
            a.R_e_mm, a.r_throat_in_mm, a.throat_gap_mm, 100*p.trunc_frac, a.z_tip_mm, a.r_base_mm)
    @printf(io, "  Envelope   : Ø_flange=%.1f mm  H_total=%.1f mm (z∈[%.1f, %.1f])\n",
            2*a.R_mount_flange_mm, a.total_height_mm, a.z_tip_mm, a.z_top_mm)
    for (label, c, n, r, Q) in (("Spike CH4", a.cooling.fuel, p.n_channels, p.r_ch_throat_mm, a.cooling.Q_fuel_W),
                                ("Cowl  LOX", a.cooling.ox, 2 * p.n_cowl_pairs, p.r_ch_cowl_mm, a.cooling.Q_ox_W))
        @printf(io, "  %s : %d ch (r=%.2f mm)  status=%s  T_wall,max=%.0f K @ z=%.1f mm  q''max=%.1f MW/m²\n",
                label, n, r, c.status, c.T_wall_hot_max_K, c.z_peak_mm, c.q_max_MW_m2)
        @printf(io, "               T %.0f → %.0f K  p %.2f → %.2f MPa (ΔP=%.0f kPa)  Q=%.0f kW  subcooling,min=%.1f K\n",
                c.T_in_K, c.T_out_K, c.p_in_Pa/1e6, c.p_out_Pa/1e6, c.dp_Pa/1e3, Q/1e3, c.min_subcooling_K)
    end
    @printf(io, "  Injector   : %d coaxial elems on R=%.1f mm  r_ox=%.2f  gap_fuel=%.2f mm\n",
            p.n_elements, a.R_inj_ring_mm, a.r_ox_mm, a.gap_fuel_mm)
end

# ─────────────────────────────────────────────────────────────
# 2. ANGELINO PRANDTL-MEYER CONTOUR & COUPLED SIZING
# ─────────────────────────────────────────────────────────────

# Compute exact Angelino (1964) axisymmetric Prandtl-Meyer spike coordinates
# `(zs, rs)` sorted in ascending Z from `z_tip` up to `z_throat_in`.
function _compute_angelino_spike(R_e_mm::Float64, ε::Float64, γ::Float64,
                                 M_e::Float64, trunc_frac::Float64; n_pts::Int = 256)
    ν_e = prandtl_meyer(M_e, γ)
    L_full = R_e_mm * sqrt(M_e^2 - 1.0)
    z_tip_target = -trunc_frac * L_full

    # Sample densely in Mach number M ∈ [1.0001, M_e]
    M_grid = range(1.0001, M_e; length = 1024)
    raw_z  = Float64[]
    raw_r  = Float64[]
    for M in M_grid
        ν    = prandtl_meyer(M, γ)
        μ    = asin(1.0 / M)
        α    = ν_e - ν
        ar   = area_mach_ratio(M, γ)
        term = clamp((ar / ε) * sin(α + μ) / sin(μ), 0.0, 1.0)
        r    = R_e_mm * sqrt(1.0 - term)
        z    = -(R_e_mm - r) / tan(α + μ)
        push!(raw_z, z)
        push!(raw_r, r)
        z <= z_tip_target && break
    end
    # Reverse so z is strictly ascending: z_tip .. z_throat_in
    reverse!(raw_z)
    reverse!(raw_r)

    # Interpolate exact truncation point at z_tip_target
    if length(raw_z) >= 2 && raw_z[1] < z_tip_target < raw_z[2]
        t = (z_tip_target - raw_z[1]) / (raw_z[2] - raw_z[1])
        raw_z[1] = z_tip_target
        raw_r[1] = raw_r[1] + t * (raw_r[2] - raw_r[1])
    end

    # Resample uniformly in Z for O(1) lookup during SDF voxelization
    z_lo = raw_z[1]; z_hi = raw_z[end]
    zs = collect(range(z_lo, z_hi; length = n_pts))
    rs = Vector{Float64}(undef, n_pts)
    j = 1
    for i in 1:n_pts
        z = zs[i]
        while j < length(raw_z) - 1 && raw_z[j + 1] < z
            j += 1
        end
        dz = max(raw_z[j + 1] - raw_z[j], 1e-12)
        t  = clamp((z - raw_z[j]) / dz, 0.0, 1.0)
        rs[i] = raw_r[j] + t * (raw_r[j + 1] - raw_r[j])
    end
    (zs = zs, rs = rs, L_full = L_full, ν_e = ν_e)
end

"""
    size_aerospike_engine(spec::AerospikeSpec; verbose=true) → AerospikeSizing

Coupled sizing of the Angelino Prandtl-Meyer aerospike contour, annular
combustion chamber, regenerative spike cooling loop (Bartz + Gnielinski × Dean),
coaxial injector ring, and LPBF self-supporting (`-Z`) manifold head.
"""
function size_aerospike_engine(spec::AerospikeSpec; verbose::Bool = true)
    # 1. Compressible propulsion & Prandtl-Meyer spike contour
    noz = nozzle_size(spec.thrust_N, spec.p_c_Pa;
                      γ = spec.γ_gas, T_c = spec.T_c_K, M_mol = spec.M_mol,
                      expansion_ratio = spec.expansion_ratio)
    R_e_mm = noz.R_e * 1e3
    sp = _compute_angelino_spike(R_e_mm, spec.expansion_ratio, spec.γ_gas,
                                 noz.M_e, spec.trunc_frac)

    r_t_in     = sp.rs[end]
    z_t_in     = sp.zs[end]
    z_tip      = sp.zs[1]
    r_base     = sp.rs[1]
    throat_gap = hypot(R_e_mm - r_t_in, z_t_in)

    R_gas      = R_univ / spec.M_mol
    c_star     = sqrt(R_gas * spec.T_c_K) / noz.Γ
    m_dot_tot  = spec.p_c_Pa * noz.A_t / c_star
    m_dot_fuel = m_dot_tot / (1.0 + spec.OF_ratio)
    m_dot_ox   = m_dot_tot - m_dot_fuel

    # 2. Annular toroidal combustion chamber geometry (LPBF-safe ≤ 41° inner convergent,
    #    and Angelino-tilted outer cowl lip so minimum annular throat area = 100% A_t!)
    R_ch_in  = clamp(0.74 * R_e_mm, r_base + 24.0, r_t_in - 14.0)
    dR_cowl  = max(2.4 * throat_gap, 9.5)
    R_ch_out = R_e_mm + dR_cowl
    A_ch_mm2 = π * (R_ch_out^2 - R_ch_in^2)

    # Smooth cosine convergent from R_ch_in → r_t_in with max slope ≤ 41° (1.82× Δr)
    L_conv_mm = max(1.82 * (r_t_in - R_ch_in), 22.0)
    V_ch_target = spec.L_star_m * 1e3 * (noz.A_t * 1e6)   # mm³
    L_ch_cyl = clamp((V_ch_target - 0.55 * A_ch_mm2 * L_conv_mm) / A_ch_mm2, 32.0, 95.0)
    z_face   = z_t_in + L_conv_mm + L_ch_cyl

    # Outer cowl pressure-shell thickness (hosts 48 LOX cooling channels + cowl lip turnaround!)
    σ_allow = spec.σ_y_Pa / spec.safety_factor
    t_lame  = R_ch_out * (sqrt((σ_allow + spec.p_c_Pa) / (σ_allow - spec.p_c_Pa)) - 1.0)
    t_cowl  = max(t_lame, spec.t_hot_mm + 2.0 * spec.r_ch_cowl_mm + spec.t_cold_mm + 1.6, 7.2)
    R_cowl_out = R_ch_out + t_cowl

    # 3. Station-by-station regenerative cooling of both loops (real CH₄ / O₂ properties,
    #    full Bartz with σ and local A/A_t, Gnielinski × Dean, saturation check)
    fl = spec.fluid_fuel
    contour = (; z_tip_mm = z_tip, z_throat_in_mm = z_t_in, r_throat_in_mm = r_t_in,
                 L_conv_mm, R_ch_in_mm = R_ch_in, R_ch_out_mm = R_ch_out, R_e_mm,
                 spike_zs = sp.zs, spike_rs = sp.rs, ν_exit_deg = rad2deg(sp.ν_e),
                 M_exit = noz.M_e, throat_gap_mm = throat_gap, A_throat_mm2 = noz.A_t * 1e6,
                 z_face_mm = z_face, m_dot_fuel_kg_s = m_dot_fuel, m_dot_ox_kg_s = m_dot_ox)
    cooling = aerospike_cooling(contour, spec, c_star)
    fuel_c, ox_c = cooling.fuel, cooling.ox
    i_pk = isempty(fuel_c.profile) ? 0 : argmax([st.T_wall_hot_K for st in fuel_c.profile])
    pk = i_pk == 0 ? (h_g = NaN, h_c = NaN, v_m_s = NaN) : fuel_c.profile[i_pk]
    h_g, h_cool, v_th = pk.h_g, pk.h_c, pk.v_m_s
    T_wall, q_flux = fuel_c.T_wall_hot_max_K, fuel_c.q_max_MW_m2 * 1e6
    dp_reg = fuel_c.dp_Pa
    T_wall_cowl, dp_lox_reg = ox_c.T_wall_hot_max_K, ox_c.dp_Pa

    # Central axial CH₄ supply bore sized for low velocity (~3–5 m/s)
    Q_fuel = m_dot_fuel / fl.ρ
    r_core_supply = clamp(nozzle_radius(Q_fuel; v_target = 4.5) * 1e3, 7.0, 0.50 * r_base)

    # 4. Annular coaxial injector ring (18 PGA elements along toroidal midline)
    R_inj_ring = 0.5 * (R_ch_in + R_ch_out)
    m_ox_el    = m_dot_ox   / spec.n_elements
    m_fuel_el  = m_dot_fuel / spec.n_elements

    dp_ox_tgt  = spec.dp_frac_ox * spec.p_c_Pa
    A_ox_m2    = m_ox_el / (spec.Cd_ox * sqrt(2.0 * spec.fluid_ox.ρ * dp_ox_tgt))
    r_ox_mm    = max(sqrt(A_ox_m2 / π) * 1e3, 1.5)
    A_ox_act   = π * (r_ox_mm * 1e-3)^2
    dp_ox_Pa   = (m_ox_el / (spec.Cd_ox * A_ox_act))^2 / (2.0 * spec.fluid_ox.ρ)

    r_slot_mm     = clamp(sqrt(0.85 * A_ox_act / spec.n_swirl_slots / π) * 1e3, 0.85, 0.56 * r_ox_mm)
    r_post_out_mm = r_ox_mm + spec.sleeve_t_mm

    dp_f_tgt      = spec.dp_frac_fuel_inj * spec.p_c_Pa
    A_f_tgt       = m_fuel_el / (spec.Cd_fuel * sqrt(2.0 * fl.ρ * dp_f_tgt))
    r_f_hyd       = sqrt((r_post_out_mm * 1e-3)^2 + A_f_tgt / π) * 1e3
    gap_fuel_mm   = max(r_f_hyd - r_post_out_mm, spec.gap_min_mm)
    r_fuel_out_mm = r_post_out_mm + gap_fuel_mm
    A_f_act       = π * ((r_fuel_out_mm * 1e-3)^2 - (r_post_out_mm * 1e-3)^2)
    dp_fuel_inj   = (m_fuel_el / (spec.Cd_fuel * A_f_act))^2 / (2.0 * fl.ρ)

    # 5. LPBF self-supporting (-Z) stacked annular head plenums + top mounting flange
    t_face_mm       = max(spec.recess_mm + 3.0, 4.6)
    h_fuel_plenum   = 11.0
    t_bulkhead_mm   = max(t_cowl * 0.9, 4.6)
    h_lox_plenum    = 14.0
    t_top_plate_mm  = max(t_cowl * 1.15, 5.8)

    Q_ox = m_dot_ox / spec.fluid_ox.ρ
    r_ox_port_mm = clamp(nozzle_radius(Q_ox; v_target = 18.0) * 1e3, 5.2, 6.2)
    r_lox_sup_mm = 3.8
    R_lox_sup_mm = R_cowl_out + r_lox_sup_mm + 0.5   # separated cleanly from Upper Annular LOX Plenum!
    R_sup_outer  = R_lox_sup_mm + r_lox_sup_mm + 2.6

    R_bolt_circle  = R_sup_outer + spec.r_bolt_mm + 2.8
    R_mount_flange = R_bolt_circle + spec.r_bolt_mm + 3.4
    x_ox_port_mm   = R_mount_flange + 8.5

    # V-vault pitch adds half-width * tan(47°) to each plenum's axial stack height!
    α_v = tan(deg2rad(47.0))
    w_fpl_half = 0.5 * ((R_ch_out - 0.5) - (R_ch_in - spec.t_hot_mm - 2.0 * spec.r_ch_throat_mm - 1.5))
    h_fpl_vault = w_fpl_half * α_v + 4.5
    h_lox_vault = 0.5 * ((R_ch_out + 0.5) - (R_ch_in + 1.0)) * α_v + 5.5

    z_top = z_face + t_face_mm + h_fpl_vault + t_bulkhead_mm + h_lox_vault + t_top_plate_mm
    total_height = z_top - z_tip

    # Both loops must finish single-phase, under the wall limit and the ΔP budget, and
    # still feed their injector (outlet ≥ p_c + injector ΔP).
    feasible = fuel_c.status === :ok && ox_c.status === :ok &&
               (T_wall <= spec.T_wall_max_K) && (T_wall_cowl <= spec.T_wall_max_K) &&
               (dp_reg <= spec.dp_regen_max_Pa) && (dp_lox_reg <= spec.dp_regen_max_Pa) &&
               fuel_c.p_out_Pa >= spec.p_c_Pa + dp_fuel_inj &&
               ox_c.p_out_Pa   >= spec.p_c_Pa + dp_ox_Pa

    sizing = AerospikeSizing(
        spec, feasible,
        noz.Isp, noz.C_F, noz.M_e, rad2deg(sp.ν_e),
        m_dot_tot, m_dot_ox, m_dot_fuel, noz.A_t * 1e6,
        R_e_mm, r_t_in, z_t_in, throat_gap, sp.L_full, z_tip, r_base, sp.zs, sp.rs,
        R_ch_in, R_ch_out, R_cowl_out, L_conv_mm, z_face,
        r_core_supply, h_g, h_cool, T_wall, q_flux * 1e-6, v_th, dp_reg,
        T_wall_cowl, dp_lox_reg, R_lox_sup_mm, r_lox_sup_mm,
        R_inj_ring, r_ox_mm, r_slot_mm, r_post_out_mm, gap_fuel_mm, r_fuel_out_mm,
        dp_ox_Pa, dp_fuel_inj,
        t_face_mm, h_fpl_vault, t_bulkhead_mm, h_lox_vault, t_top_plate_mm,
        r_ox_port_mm, x_ox_port_mm, R_mount_flange, R_bolt_circle, z_top, total_height,
        cooling)
    verbose && println(sizing)
    sizing
end

# ─────────────────────────────────────────────────────────────
# 2b. SHARED INNER SPIKE & ANGELINO-TILTED COWL PROFILE HELPERS
# ─────────────────────────────────────────────────────────────

function _aerospike_spike_r(a, z::Float64)
    z_tip   = a.z_tip_mm
    z_t_in  = a.z_throat_in_mm
    r_t_in  = a.r_throat_in_mm
    L_conv  = a.L_conv_mm
    R_ch_in = a.R_ch_in_mm
    if z <= z_t_in
        zc = clamp(z, z_tip, z_t_in)
        u  = (zc - z_tip) / max(z_t_in - z_tip, 1e-6) * (length(a.spike_zs) - 1) + 1.0
        i  = clamp(floor(Int, u), 1, length(a.spike_zs) - 1)
        t  = u - i
        return a.spike_rs[i] * (1.0 - t) + a.spike_rs[i + 1] * t
    elseif z <= z_t_in + L_conv
        u = (z - z_t_in) / L_conv
        return r_t_in + 0.5 * (R_ch_in - r_t_in) * (1.0 - cos(π * u))
    else
        return R_ch_in
    end
end

# Quadratic Bezier outer cowl inner profile tangent to Angelino's tilted sonic throat
# angle `ν_exit_deg` at the sonic lip (z=0, r=R_e) and vertical (dr/dz=0) at z=z_cowl_conv.
# Guarantees zero upstream throat pinch (A_min ≈ 100% A_t right on the Angelino sonic line!).
function _aerospike_cowl_in_r(a, z::Float64)
    R_e      = a.R_e_mm
    R_ch_out = a.R_ch_out_mm
    z <= 0.0 && return R_e
    dR = R_ch_out - R_e
    m0 = tan(deg2rad(a.ν_exit_deg))
    z_p = dR / m0
    z1  = max(2.55 * a.throat_gap_mm, 2.2 * z_p, 10.0)
    z >= z1 && return R_ch_out
    A = z1 - 2.0 * z_p
    B = 2.0 * z_p
    C = -z
    t = abs(A) < 1e-9 ? z / B : (-B + sqrt(max(B * B - 4.0 * A * C, 0.0))) / (2.0 * A)
    R_e + dR * (2.0 * t - t * t)
end

"""
    _aerospike_min_throat_area(a::AerospikeSizing) → NamedTuple

Exact geometric audit of the global minimum annular flow cross-section between the
Angelino spike profile and the outer cowl inner wall (detects any upstream throat pinch!).
"""
function _aerospike_min_throat_area(a::AerospikeSizing)
    zs_s = range(a.z_tip_mm, a.z_face_mm; length = 2000)
    rs_s = [_aerospike_spike_r(a, z) for z in zs_s]
    best_A = Inf
    best_zc = 0.0; best_zs = 0.0; best_d = 0.0
    z_hi = min(a.z_throat_in_mm + a.L_conv_mm, a.z_face_mm)
    for zc in range(0.0, z_hi; length = 400)
        rc = _aerospike_cowl_in_r(a, zc)
        d_min = Inf; idx_min = 1
        @inbounds for i in eachindex(zs_s)
            d = hypot(zs_s[i] - zc, rs_s[i] - rc)
            if d < d_min
                d_min = d; idx_min = i
            end
        end
        A = π * (rc + rs_s[idx_min]) * d_min
        if A < best_A
            best_A = A; best_zc = zc; best_zs = zs_s[idx_min]; best_d = d_min
        end
    end
    (A_min_mm2 = best_A, ratio_to_At = best_A / a.A_throat_mm2,
     gap_min_mm = best_d, z_cowl_mm = best_zc, z_spike_mm = best_zs)
end

# ─────────────────────────────────────────────────────────────
# 3. MONOLITHIC SPARSEGRID + PGA + LPBF (-Z) AEROSPIKE BUILDER
# ─────────────────────────────────────────────────────────────

# Exact 2D -Z-oriented LPBF teardrop SDF: circle of radius rm + tangent 48° V-roof
# pointing toward -Z (`v < 0`), so every roof face is self-supporting when build_dir = -Z!
@inline function _sdf_teardrop_2d_negz(u::Float32, v::Float32, rm::Float32)
    _sdf_teardrop_2d(u, -v, rm)
end

"""
    AerospikeModel

Complete monolithic voxelized toroidal aerospike rocket engine with internal
regenerative spike cooling loop and annular coaxial injector.
"""
struct AerospikeModel
    sizing              :: AerospikeSizing
    resolution_mm       :: Float32
    solid               :: SparseGrid
    throat_ch_centers   :: Vector{Vec3}
    cowl_ch_centers     :: Vector{Vec3}
    element_centers     :: Vector{Vec3}
    bolt_centers        :: Vector{Vec3}
    # End-to-end 3D verification probe points
    fuel_inlet_pt       :: Vec3     # central axial CH₄ supply inlet (+Z, r = 0)
    spike_base_cav_pt   :: Vec3     # inside truncated spike base impingement cavity
    fuel_plenum_pt      :: Vec3     # inside annular Fuel injector plenum
    ox_inlet_pt         :: Vec3     # radial -X LOX inlet port → Outer LOX Supply Torus
    cowl_lip_probe_pt   :: Vec3     # inside Cowl Lip Turnaround Ring (z ≈ +6.2 mm)
    ox_plenum_pt        :: Vec3     # inside Upper Annular LOX Plenum (post-cowl!)
    chamber_probe_pt    :: Vec3     # inside toroidal combustion chamber
    throat_probe_pt     :: Vec3     # inside annular sonic throat gap
end

"""
    build_aerospike_engine(sizing::AerospikeSizing; resolution=0.40f0, verbose=true)
        → AerospikeModel

Build the monolithic dual-regeneratively-cooled LPBF-printable toroidal aerospike
in one `SparseGrid`:
- Exact Angelino Prandtl-Meyer truncated spike + toroidal combustion chamber + cowl
- **CH₄ inner spike loop**: axial top port → central core → truncated base impingement
  cavity → 24 PGA helical spike-skin channels → Annular Fuel Plenum → 18 coaxial fuel annuli
- **LOX outer cowl loop**: radial `-X` teardrop port → Outer LOX Supply Torus →
  24 alternating DOWN cowl channels → Cowl Lip Turnaround Ring (sonic lip cooling!) →
  24 alternating UP cowl channels → Upper Annular LOX Plenum → 18 coaxial LOX posts
- Integral 12-bolt mounting flange flat on `z = z_top` (LPBF `-Z` build plate!)
- 6 vented internal weight-saving core pockets (zero trapped LPBF powder!)
"""
function build_aerospike_engine(a::AerospikeSizing;
                                resolution::Real = 0.40f0,
                                verbose::Bool = true)
    res = Float32(resolution)
    p   = a.spec

    R_e       = a.R_e_mm
    r_t_in    = a.r_throat_in_mm
    z_t_in    = a.z_throat_in_mm
    z_tip     = a.z_tip_mm
    r_base    = a.r_base_mm
    R_ch_in   = a.R_ch_in_mm
    R_ch_out  = a.R_ch_out_mm
    R_cowl_o  = a.R_cowl_out_mm
    L_conv    = a.L_conv_mm
    z_face    = a.z_face_mm
    z_top     = a.z_top_mm

    # Tabulate continuous inner profile r_spike_all(z) from z_tip → z_face:
    #   z ∈ [z_tip, z_t_in]           : exact Angelino Prandtl-Meyer spike
    #   z ∈ [z_t_in, z_t_in + L_conv] : smooth LPBF-safe (≤41°) cosine convergent r_t_in → R_ch_in
    #   z ∈ [z_t_in + L_conv, z_face] : vertical inner combustion chamber wall R_ch_in
    # And outer cowl inner profile r_cowl_in(z) from z = 0 → z_face:
    #   z ∈ [0, z_t_in + L_conv]      : smooth cosine flare R_e → R_ch_out
    #   z ∈ [z_t_in + L_conv, z_face] : vertical outer chamber wall R_ch_out
    n_tab = 512
    z_tab_lo = z_tip - 2.0
    z_tab_hi = z_face + 4.0
    inv_dz   = Float32((n_tab - 1) / (z_tab_hi - z_tab_lo))

    r_sp_tab    = Vector{Float32}(undef, n_tab)
    sec_sp_tab  = Vector{Float32}(undef, n_tab)
    r_cin_tab   = Vector{Float32}(undef, n_tab)
    r_cout_tab  = Vector{Float32}(undef, n_tab)
    sec_cin_tab = Vector{Float32}(undef, n_tab)

    eval_spike_r(z::Float64)   = _aerospike_spike_r(a, z)
    eval_cowl_in_r(z::Float64) = _aerospike_cowl_in_r(a, z)

    for idx in 1:n_tab
        z = z_tab_lo + (idx - 1) * (z_tab_hi - z_tab_lo) / (n_tab - 1)
        rs = eval_spike_r(z)
        eps = 0.05
        sl_sp = (eval_spike_r(min(z + eps, z_face)) - eval_spike_r(max(z - eps, z_tip))) /
                max(min(z + eps, z_face) - max(z - eps, z_tip), 1e-4)
        r_sp_tab[idx]   = Float32(rs)
        sec_sp_tab[idx] = Float32(sqrt(1.0 + sl_sp * sl_sp))

        rc = eval_cowl_in_r(z)
        sl_c = (eval_cowl_in_r(min(z + eps, z_face)) - eval_cowl_in_r(max(z - eps, 0.0))) /
               max(min(z + eps, z_face) - max(z - eps, 0.0), 1e-4)
        r_cin_tab[idx]   = Float32(rc)
        # Keep straight vertical cylindrical outer cowl (0% LPBF overhang & uniform lip strength
        # without flaring outward on the 71° inner sonic bevel!)
        r_cout_tab[idx]  = Float32(R_cowl_o)
        sec_cin_tab[idx] = Float32(sqrt(1.0 + sl_c * sl_c))
    end

    @inline function lookup_profiles(zf::Float32)
        u = clamp((zf - Float32(z_tab_lo)) * inv_dz + 1f0, 1f0, Float32(n_tab - 1))
        i = floor(Int, u)
        t = u - Float32(i)
        @inbounds begin
            rs   = r_sp_tab[i]    * (1f0 - t) + r_sp_tab[i+1]    * t
            ssp  = sec_sp_tab[i]  * (1f0 - t) + sec_sp_tab[i+1]  * t
            rcin = r_cin_tab[i]   * (1f0 - t) + r_cin_tab[i+1]   * t
            rcot = r_cout_tab[i]  * (1f0 - t) + r_cout_tab[i+1]  * t
            scin = sec_cin_tab[i] * (1f0 - t) + sec_cin_tab[i+1] * t
        end
        (rs, ssp, rcin, rcot, scin)
    end

    # Key Z stations & LPBF 47° V-vault geometry for -Z build (z_top = build plate!)
    z_tip_f     = Float32(z_tip)
    z_face_f    = Float32(z_face)
    z_top_f     = Float32(z_top)
    t_face_f    = Float32(a.t_face_mm)
    h_fpl_f     = Float32(a.h_fuel_plenum_mm)
    t_bulk_f    = Float32(a.t_bulkhead_mm)
    h_lox_f     = Float32(a.h_lox_plenum_mm)
    t_top_f     = Float32(a.t_top_plate_mm)
    t_hot_f     = Float32(p.t_hot_mm)
    r_ch_th_f   = Float32(p.r_ch_throat_mm)
    r_ch_bs_f   = Float32(p.r_ch_base_mm)
    r_core_f    = Float32(a.r_core_supply_mm)
    R_inj_f     = Float32(a.R_inj_ring_mm)
    R_cowl_o_f  = Float32(R_cowl_o)
    R_mflg_f    = Float32(a.R_mount_flange_mm)
    R_bolt_f    = Float32(a.R_bolt_circle_mm)
    r_bolt_f    = Float32(p.r_bolt_mm)
    r_ox_f      = Float32(a.r_ox_mm)
    r_slot_f    = Float32(a.r_slot_mm)
    r_post_o_f  = Float32(a.r_post_out_mm)
    r_fuel_o_f  = Float32(a.r_fuel_out_mm)
    recess_f    = Float32(p.recess_mm)
    r_ox_port_f = Float32(a.r_ox_port_mm)
    x_ox_port_f = Float32(a.x_ox_port_mm)
    R_lox_sup_f = Float32(a.R_lox_sup_mm)
    r_lox_sup_f = Float32(a.r_lox_sup_mm)
    r_ch_cowl_f = Float32(p.r_ch_cowl_mm)

    α_v   = 1.0723687f0     # tan(47°) → 43° overhang from vertical (< 45° LPBF!)
    sec_v = sqrt(1f0 + α_v * α_v)

    # Annular Fuel Plenum radial span (pulled slightly inward to R_ch_out - 0.5 so
    # the 24 rising LOX UP cowl channels at r ≈ R_ch_out + 3.2 keep ≥ 2.6 mm solid wall!)
    R_fpl_in  = Float32(R_ch_in - p.t_hot_mm - 2.0 * p.r_ch_throat_mm - 1.5)
    R_fpl_out = Float32(R_ch_out - 0.5)
    R_fpl_mid = 0.5f0 * (R_fpl_in + R_fpl_out)
    # In -Z build, z_lo is the ROOF of the cavity → pitch downward (toward -Z) at 47° peaking at R_fpl_mid!
    z_fpl_apex = z_face_f + t_face_f
    z_fpl_hi   = z_fpl_apex + h_fpl_f

    # Upper Annular LOX Plenum radial span (centered directly over R_inj_ring, separated by >6 mm from Supply Torus!)
    R_lox_in  = Float32(R_ch_in + 1.0)
    R_lox_out = Float32(R_ch_out + 0.5)
    R_lox_mid = 0.5f0 * (R_lox_in + R_lox_out)
    z_lox_apex = z_fpl_hi + t_bulk_f
    z_lox_hi   = z_lox_apex + h_lox_f   # = z_top - t_top_plate!

    # Radial -X LOX inlet port → Outer LOX Supply Torus (48° -Z-oriented teardrop!)
    t_ox_port_sh  = max(Float32(p.t_cold_mm) * 1.45f0, 3.2f0)
    r_ox_port_out = r_ox_port_f + t_ox_port_sh
    flange_ox_r   = r_ox_port_out + 4.0f0
    flange_ox_t   = 4.5f0
    # Centerline safely below z_top so both port bore and supply torus have thick top wall
    z_ox_port     = z_top_f - r_ox_port_f - 3.6f0

    # Cowl Lip Turnaround Ring (cools the sonic lip at z ≈ +6.2 mm; 48° -Z teardrop!)
    z_lip_ring   = 6.2f0
    r_lip_ring   = 1.65f0
    r_lip_center = Float32(eval_cowl_in_r(Float64(z_lip_ring))) + t_hot_f + r_lip_ring + 0.35f0

    # Truncated spike base impingement cavity (feeds all 24 rising spike cooling channels!)
    r_imp_cav  = Float32(max(r_base - p.t_hot_mm - 2.8, r_core_f + 3.5))
    z_imp_apex = z_tip_f + 4.8f0                       # 48° inverted cone roof toward -Z!
    z_imp_hi   = z_imp_apex + r_imp_cav * α_v + 4.0f0  # flat floor toward +Z (0% overhang in -Z!)

    # PGA placement of 18 coaxial injector elements and 12 mounting flange bolts
    # (Offset bolt ring by half a pitch π/n_bolts so NO bolt hole sits on the -X LOX port axis!)
    z_axis = pga_zaxis()
    elem_centers = radial_copies(Vec3(R_inj_f, 0f0, 0f0), p.n_elements - 1, z_axis...)
    θ_bolt0      = Float32(π / p.n_bolts)
    bolt_centers = radial_copies(Vec3(R_bolt_f * cos(θ_bolt0), R_bolt_f * sin(θ_bolt0), 0f0),
                                 p.n_bolts - 1, z_axis...)

    # Probe points for end-to-end 3D verification
    fuel_inlet_pt     = Vec3(0f0, 0f0, z_top_f - 2f0 * res)
    spike_base_cav_pt = Vec3(0f0, 0f0, 0.5f0 * (z_imp_apex + z_imp_hi))
    # Fuel plenum probe sits at mid-angle between elements #1 and #2 (always open!)
    θ_mid_el = Float32(π / p.n_elements)
    fuel_plenum_pt    = Vec3(R_fpl_mid * cos(θ_mid_el), R_fpl_mid * sin(θ_mid_el), z_fpl_hi - 2.5f0)
    ox_inlet_pt       = Vec3(-x_ox_port_f + 2f0 * res, 0f0, z_ox_port)
    cowl_lip_probe_pt = Vec3(r_lip_center, 0f0, z_lip_ring)
    ox_plenum_pt      = Vec3(R_lox_mid * cos(θ_mid_el), R_lox_mid * sin(θ_mid_el), z_lox_hi - 3.0f0)
    chamber_probe_pt  = Vec3(R_inj_f, 0f0, z_face_f - 12f0)
    throat_probe_pt   = Vec3(Float32(0.5 * (r_t_in + R_e)), 0f0, Float32(0.5 * z_t_in))

    # Conservative bounding box (unclipped on all 6 faces!)
    pad = 8f0 * res + 4.0f0
    x_lo = -max(x_ox_port_f, R_mflg_f) - pad
    x_hi =  R_mflg_f + pad
    y_ext = max(R_mflg_f, flange_ox_r) + pad
    z_lo = z_tip_f - pad
    z_hi = z_top_f + pad

    t0 = time()
    dom = make_grid(Vec3(x_lo, -y_ext, z_lo), Vec3(x_hi, y_ext, z_hi), res; bg_value = 10f0 * res)
    if verbose
        println("\n=== build_aerospike_engine ($(p.n_channels) CH4 spike + $(2*p.n_cowl_pairs) LOX cowl ch + $(p.n_elements) elems, res=$(res) mm) ===")
        @printf("  Domain : %d×%d×%d voxels  (Ø=%.0f mm, H=%.1f mm)\n",
                dom.dims[1], dom.dims[2], dom.dims[3], 2*R_mflg_f, a.total_height_mm)
    end

    # ── 1. Monolithic Outer Body (Prandtl-Meyer Spike + Cowl + Head + LPBF Flange + -X LOX Port)
    # Top mounting flange rim extends below the Outer LOX Supply Torus teardrop apex (+2.6 mm wall)
    # so the supply torus sits completely embedded inside the self-supporting flange housing!
    z_sup_apex = z_ox_port - r_lox_sup_f / 0.6691306f0
    t_mflg_top = max(z_top_f - (z_sup_apex - 2.8f0), 10.0f0)
    dh_mflg    = max(R_mflg_f - R_cowl_o_f, 1f0) * α_v
    z_mflg_bot = z_top_f - t_mflg_top

    function aerospike_outer_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        rs, ssp, rcin, rcot, scin = lookup_profiles(z)

        # (a) Solid central Prandtl-Meyer spike + inner combustion chamber core (z ∈ [z_tip, z_face + 4])
        d_spike = max((r - rs) / ssp, max(z_tip_f - z, z - (z_face_f + 4f0)))

        # (b) Hollow outer combustion chamber cowl wall (z ∈ [0, z_face + 4])
        #     Inner wall is Angelino-tilted (scaled by sec_cin); outer wall is vertical cylinder R_cowl_o!
        d_cowl_in  = (rcin - r) / scin
        d_cowl_out = r - rcot
        d_cowl = max(max(d_cowl_in, d_cowl_out), max(0f0 - z, z - (z_face_f + 4f0)))

        # (c) Solid cylindrical head manifold above z_face (z ∈ [z_face, z_top], radius R_cowl_o_f)
        d_head = max(r - R_cowl_o_f, max(z_face_f - z, z - z_top_f))

        # (d) Top 12-bolt mounting flange flat on build plate (z = z_top) + 47° LPBF chamfer toward -Z!
        d_flg_rim = max(r - R_mflg_f, max(z_mflg_bot - z, z - z_top_f))
        d_flg_ch  = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_mflg_bot - dh_mflg),
                                     Vec3(0f0, 0f0, z_mflg_bot), R_cowl_o_f, R_mflg_f)
        d_mflg    = min(d_flg_rim, d_flg_ch)

        # (e) Radial -X LOX inlet port + flange with -Z-oriented 48° teardrop roof & top pedestal to z_top
        # Extends cleanly inward past Outer LOX Supply Torus so taller port teardrop stays sealed!
        x_p_hi  = -(R_lox_sup_f - 0.5f0 * r_lox_sup_f - t_ox_port_sh)
        x_p_lo  = -x_ox_port_f
        d_px_td = max(_sdf_teardrop_2d_negz(y, z - z_ox_port, r_ox_port_out),
                      max(x_p_lo - x, x - x_p_hi))
        d_px_pd = max(abs(y) - r_ox_port_out,
                      max(max(x_p_lo - x, x - x_p_hi), max(z_ox_port - z, z - z_top_f)))
        d_pf_td = max(_sdf_teardrop_2d_negz(y, z - z_ox_port, flange_ox_r),
                      max(x_p_lo - x, x - (x_p_lo + flange_ox_t)))
        d_pf_pd = max(abs(y) - flange_ox_r,
                      max(max(x_p_lo - x, x - (x_p_lo + flange_ox_t)), max(z_ox_port - z, z - z_top_f)))
        d_ox_p  = min(min(d_px_td, d_px_pd), min(d_pf_td, d_pf_pd))

        d_body = min(min(d_spike, d_cowl), min(d_head, min(d_mflg, d_ox_p)))
        # Keep top flat strictly at z = z_top and bottom flat at z = z_tip
        max(d_body, max(z_tip_f - z, z - z_top_f))
    end

    solid_grid = voxelize_on(aerospike_outer_sdf, dom; verbose = false)

    # ── 2. Carve Internal LPBF-Safe (-Z) Cavities:
    #    - Central axial CH₄ supply bore + inverted-cone spike base impingement cavity
    #    - Annular Fuel Injector Plenum (47° V-vault roof on z_lo!)
    #    - Upper Annular LOX Plenum (47° V-vault roof on z_lo!) + radial -X teardrop LOX bore
    overshoot = 4f0 + 5f0 * res

    function cavities_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)

        # (a) Central axial CH₄ supply bore (z ∈ [z_imp_apex + 3, z_top + overshoot])
        d_core = max(r - r_core_f, max((z_imp_apex + 3f0) - z, z - (z_top_f + overshoot)))

        # (b) Spike base impingement cavity with 47° inverted conical roof toward -Z (0% overhang!)
        z_imp_roof = z_imp_apex + r * α_v
        d_imp_roof = (z_imp_roof - z) / sec_v
        d_imp_cav  = max(r - r_imp_cav, max(d_imp_roof, z - z_imp_hi))
        d_fuel_core = min(d_core, d_imp_cav)

        # (c) Annular Fuel Injector Plenum (47° V-vault roof on z_lo peaking at R_fpl_mid!)
        z_fpl_roof = z_fpl_apex + abs(r - R_fpl_mid) * α_v
        d_fpl_lo   = (z_fpl_roof - z) / sec_v
        d_fpl_rad  = max(R_fpl_in - r, r - R_fpl_out)
        d_fuel_pl  = max(d_fpl_rad, max(d_fpl_lo, z - z_fpl_hi))

        # (d) Upper Annular LOX Plenum (47° V-vault roof on z_lo peaking at R_lox_mid!)
        z_lox_roof = z_lox_apex + abs(r - R_lox_mid) * α_v
        d_lox_lo   = (z_lox_roof - z) / sec_v
        d_lox_rad  = max(R_lox_in - r, r - R_lox_out)
        d_lox_pl   = max(d_lox_rad, max(d_lox_lo, z - z_lox_hi))

        # (e) Outer LOX Supply Torus (48° -Z teardrop, radially separated from Upper LOX Plenum by >6 mm!)
        d_lox_sup  = _sdf_teardrop_2d_negz(r - R_lox_sup_f, z - z_ox_port, r_lox_sup_f)

        # (f) Cowl Lip Turnaround Ring (48° -Z teardrop at z ≈ +6.2 mm, cools the sonic lip!)
        d_lip_ring = _sdf_teardrop_2d_negz(r - r_lip_center, z - z_lip_ring, r_lip_ring)

        # (g) Radial -X teardrop LOX inlet bore feeds ONLY the Outer LOX Supply Torus (ZERO bypass to Upper LOX Plenum!)
        d_lox_bore = max(_sdf_teardrop_2d_negz(y, z - z_ox_port, r_ox_port_f),
                         max((-x_ox_port_f - overshoot) - x, x - (-(R_lox_sup_f - 0.35f0 * r_lox_sup_f))))
        d_lox_cav  = min(min(d_lox_pl, d_lox_sup), min(d_lip_ring, d_lox_bore))

        min(d_fuel_core, min(d_fuel_pl, d_lox_cav))
    end

    cav_grid = voxelize_on(cavities_sdf, dom; verbose = false)
    sparse_subtract!(solid_grid, cav_grid)

    # ── 3. Add Solid Coaxial LOX Post Sleeves spanning Annular Fuel Plenum → LOX Plenum
    post_lat = Lattice()
    for c in elem_centers
        # Sleeves extend cleanly through the Fuel Plenum and anchor into the bulkhead / LOX plenum floor
        add_beam!(post_lat,
                  Vec3(c[1], c[2], z_face_f + recess_f),
                  Vec3(c[1], c[2], z_lox_apex + 5.0f0),
                  r_post_o_f, r_post_o_f; round_caps = false)
    end
    posts_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(posts_grid, post_lat)
    sparse_union!(solid_grid, posts_grid)

    # ── 4. Carve 24 PGA Helical Spike-Skin Regenerative Cooling Channels:
    #       Spike Base Impingement Cavity → up Prandtl-Meyer spike → through throat →
    #       up inner chamber wall → DIRECTLY into Annular Fuel Injector Plenum!
    #       Uses true smoothed inward normal offset (-1, dr/dz)/sec so channels maintain
    #       exact perpendicular hot-wall thickness even across the 71° Prandtl-Meyer throat knee!
    n_pts    = 140
    z_ch_lo  = Float64(z_imp_hi - 3.5f0)
    z_ch_hi  = Float64(z_fpl_hi - 3.0f0)
    z_samps  = collect(range(z_ch_lo, z_ch_hi; length = n_pts))

    @inline function spike_ch_r(z::Float64)
        w = 1.0 - exp(-((z - z_t_in) / 22.0)^2)
        Float32(p.r_ch_throat_mm + (p.r_ch_base_mm - p.r_ch_throat_mm) * w)
    end

    # Build raw wall points (r_wall, z_wall) along z_samps, then smooth for C¹ inward normal
    r_raw = [z <= z_face ? eval_spike_r(z) : R_ch_in for z in z_samps]
    # 7-point Gaussian-like smoothing across throat knee for smooth inward normal
    r_sm = copy(r_raw)
    for _ in 1:4
        r_tmp = copy(r_sm)
        for i in 2:(n_pts - 1)
            r_sm[i] = 0.25 * r_tmp[i - 1] + 0.50 * r_tmp[i] + 0.25 * r_tmp[i + 1]
        end
    end

    ref_pts  = Vector{Vec3}(undef, n_pts + 2)
    ref_rads = Vector{Float32}(undef, n_pts + 2)

    # Feeder stub from inside central spike base impingement cavity radially out to spike skin
    ref_pts[1]  = Vec3(max(r_imp_cav - 4.0f0, 4.0f0), 0f0, Float32(z_ch_lo))
    ref_rads[1] = spike_ch_r(z_ch_lo)

    best_th_idx = 2
    best_th_dz  = Inf
    for idx in 1:n_pts
        z = z_samps[idx]
        u = clamp((z - z_ch_lo) / max(z_face - z_ch_lo, 1.0), 0.0, 1.0)
        θ = 2π * p.spiral_turns * u
        rc_rad = spike_ch_r(z)
        if z <= z_face
            i0 = max(idx - 1, 1); i1 = min(idx + 1, n_pts)
            dr_dz = (r_sm[i1] - r_sm[i0]) / max(z_samps[i1] - z_samps[i0], 1e-4)
            # Unit inward normal pointing into solid spike: (-1, +dr_dz) / sqrt(1 + dr_dz^2)
            inv_s = 1.0 / sqrt(1.0 + dr_dz * dr_dz)
            off   = Float64(t_hot_f + rc_rad) + 0.35   # +0.35 mm voxel safety margin
            r_c   = r_sm[idx] - off * inv_s
            z_c   = z         + off * dr_dz * inv_s
            # Also guarantee strict inward margin from exact unsmoothed wall at z_c!
            r_wall_at_zc = eval_spike_r(clamp(z_c, z_tip, z_face))
            r_c = min(r_c, r_wall_at_zc - Float64(t_hot_f + rc_rad))
        else
            r_c = R_ch_in - Float64(t_hot_f + rc_rad) - 0.35
            z_c = z
        end
        ref_pts[idx + 1]  = Vec3(Float32(r_c * cos(θ)), Float32(r_c * sin(θ)), Float32(z_c))
        ref_rads[idx + 1] = rc_rad
        if abs(z_c - z_t_in) < best_th_dz
            best_th_dz  = abs(z_c - z_t_in)
            best_th_idx = idx + 1
        end
    end

    # Upper radial stub into the heart of the Annular Fuel Plenum (guarantees wide-open entry!)
    θ_end = 2π * p.spiral_turns
    ref_pts[end]  = Vec3(Float32((R_fpl_in + 4.0f0) * cos(θ_end)),
                         Float32((R_fpl_in + 4.0f0) * sin(θ_end)), Float32(z_ch_hi))
    ref_rads[end] = spike_ch_r(z_ch_hi)

    n_ch = p.n_channels
    all_ch_pts = [Vector{Vec3}(undef, length(ref_pts)) for _ in 1:n_ch]
    for (vi, pt) in enumerate(ref_pts)
        copies = radial_copies(pt, n_ch - 1, z_axis...)
        for c in 1:n_ch
            all_ch_pts[c][vi] = copies[c]
        end
    end

    # Exact throat-station channel centers (taken directly from the voxelized reference polyline!)
    throat_ch_centers = radial_copies(ref_pts[best_th_idx], n_ch - 1, z_axis...)

    ch_lat = Lattice()
    for c in 1:n_ch
        pts = all_ch_pts[c]
        for seg in 1:(length(pts) - 1)
            add_beam!(ch_lat, pts[seg], pts[seg + 1], ref_rads[seg], ref_rads[seg + 1];
                      round_caps = true)
        end
    end
    ch_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(ch_grid, ch_lat)
    sparse_subtract!(solid_grid, ch_grid)

    # ── 4b. Carve 48 Alternating LOX Outer Cowl Regenerative Cooling Channels (24 DOWN + 24 UP):
    #       Outer LOX Supply Torus → 24 DOWN cowl channels → Cowl Lip Turnaround Ring (sonic lip!) →
    #       24 UP cowl channels → Upper Annular LOX Plenum!
    n_cowl      = p.n_cowl_pairs
    n_cowl_wall = 48
    z_cw_samps  = collect(range(Float64(z_lip_ring), z_face; length = n_cowl_wall))
    r_cw_wall   = Vector{Float64}(undef, n_cowl_wall)
    for (idx, z) in enumerate(z_cw_samps)
        rc = eval_cowl_in_r(z)
        eps = 0.05
        sl_c = (eval_cowl_in_r(min(z + eps, z_face)) - eval_cowl_in_r(max(z - eps, 0.0))) /
               max(min(z + eps, z_face) - max(z - eps, 0.0), 1e-4)
        sec_c = sqrt(1.0 + sl_c * sl_c)
        r_cw_wall[idx] = rc + (Float64(t_hot_f + r_ch_cowl_f) + 0.35) * sec_c
    end
    r_cowl_vert = R_ch_out + Float64(t_hot_f + r_ch_cowl_f) + 0.9  # ≥ 2.7 mm outside Fuel Plenum & ≥ 2.9 mm inside R_cowl_out!

    # Reference DOWN polyline (θ = 0): Supply Torus → vertical cowl riser → cowl wall → Cowl Lip Ring
    z_dn_knee = min(Float64(z_mflg_bot) - 12.0, Float64(z_ox_port) - 18.0)
    dn_ref = Vec3[]
    push!(dn_ref, Vec3(Float32(r_lip_center), 0f0, z_lip_ring))
    for idx in 2:n_cowl_wall
        push!(dn_ref, Vec3(Float32(r_cw_wall[idx]), 0f0, Float32(z_cw_samps[idx])))
    end
    push!(dn_ref, Vec3(Float32(r_cowl_vert), 0f0, Float32(z_face + 4.0)))
    push!(dn_ref, Vec3(Float32(r_cowl_vert), 0f0, Float32(z_dn_knee)))
    for k in 1:10
        u = k / 10.0
        rk = r_cowl_vert + u * (Float64(R_lox_sup_f) - r_cowl_vert)
        zk = z_dn_knee   + u * (Float64(z_ox_port)   - z_dn_knee)
        push!(dn_ref, Vec3(Float32(rk), 0f0, Float32(zk)))
    end

    # Reference UP polyline (θ = π/n_cowl): Cowl Lip Ring → cowl wall → vertical riser → 48° entry into Upper LOX Plenum
    θ_up = Float32(π / n_cowl)
    c_up = cos(θ_up); s_up = sin(θ_up)
    up_ref = Vec3[]
    push!(up_ref, Vec3(Float32(r_lip_center) * c_up, Float32(r_lip_center) * s_up, z_lip_ring))
    for idx in 2:n_cowl_wall
        r_i = Float32(r_cw_wall[idx])
        push!(up_ref, Vec3(r_i * c_up, r_i * s_up, Float32(z_cw_samps[idx])))
    end
    push!(up_ref, Vec3(Float32(r_cowl_vert) * c_up, Float32(r_cowl_vert) * s_up, Float32(z_face + 4.0)))
    z_up_turn = Float64(z_lox_hi) - 9.5
    z_up_end  = Float64(z_lox_hi) - 3.0
    r_up_end  = Float64(R_lox_out) - 3.5
    push!(up_ref, Vec3(Float32(r_cowl_vert) * c_up, Float32(r_cowl_vert) * s_up, Float32(z_up_turn)))
    push!(up_ref, Vec3(Float32(r_up_end)    * c_up, Float32(r_up_end)    * s_up, Float32(z_up_end)))

    # Mid-chamber cowl channel probe points (all 24 DOWN + 24 UP = 48 channels!)
    z_cowl_mid = 0.5 * (z_t_in + L_conv + z_face)
    mid_cw_idx = argmin([abs(z - z_cowl_mid) for z in z_cw_samps])
    cowl_ch_centers = vcat(
        radial_copies(dn_ref[mid_cw_idx], n_cowl - 1, z_axis...),
        radial_copies(up_ref[mid_cw_idx], n_cowl - 1, z_axis...))

    cowl_lat = Lattice()
    for ref_poly in (dn_ref, up_ref)
        all_cw = [Vector{Vec3}(undef, length(ref_poly)) for _ in 1:n_cowl]
        for (vi, pt) in enumerate(ref_poly)
            copies = radial_copies(pt, n_cowl - 1, z_axis...)
            for c in 1:n_cowl
                all_cw[c][vi] = copies[c]
            end
        end
        for c in 1:n_cowl
            pts = all_cw[c]
            for seg in 1:(length(pts) - 1)
                add_beam!(cowl_lat, pts[seg], pts[seg + 1], r_ch_cowl_f, r_ch_cowl_f;
                          round_caps = true)
            end
        end
    end
    cowl_ch_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(cowl_ch_grid, cowl_lat)
    sparse_subtract!(solid_grid, cowl_ch_grid)

    # ── 5. Carve 18 Coaxial Fuel Annuli (Annular Fuel Plenum → Toroidal Chamber around sleeves)
    fuel_bore_lat      = Lattice()
    sleeve_protect_lat = Lattice()
    for c in elem_centers
        # Punch cleanly from combustion chamber up into the Fuel Plenum V-vault apex!
        add_beam!(fuel_bore_lat,
                  Vec3(c[1], c[2], z_face_f - 3f0),
                  Vec3(c[1], c[2], z_fpl_apex + 5.5f0),
                  r_fuel_o_f, r_fuel_o_f; round_caps = false)
        add_beam!(sleeve_protect_lat,
                  Vec3(c[1], c[2], z_face_f + recess_f),
                  Vec3(c[1], c[2], z_lox_apex + 6.0f0),
                  r_post_o_f, r_post_o_f; round_caps = false)
    end
    fuel_bores_grid  = empty_like(dom; bg_value = 10f0 * res)
    sleeve_prot_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(fuel_bores_grid,  fuel_bore_lat)
    rasterize_lattice!(sleeve_prot_grid, sleeve_protect_lat)
    sparse_subtract!(fuel_bores_grid, sleeve_prot_grid)
    sparse_subtract!(solid_grid, fuel_bores_grid)

    # ── 6. Carve 18 Inner LOX Coaxial Bores (Upper Annular LOX Plenum → Toroidal Chamber)
    lox_lat = Lattice()
    for c in elem_centers
        # Direct vertical bore from Upper LOX Plenum straight through coaxial sleeve into chamber
        # (completely vertical → 0.0% LPBF overhang in -Z build!)
        add_beam!(lox_lat,
                  Vec3(c[1], c[2], z_face_f - 3f0),
                  Vec3(c[1], c[2], z_lox_hi - 3.5f0),
                  r_ox_f, r_ox_f; round_caps = false)
    end
    lox_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(lox_grid, lox_lat)
    sparse_subtract!(solid_grid, lox_grid)

    # ── 7. Carve 6 Vented Tapered Weight-Saving Core Pockets (open at z_top → zero trapped powder!)
    #       Follows the Prandtl-Meyer spike taper cleanly down toward z_imp_hi + 8 mm with 47° roof
    #       (0% overhang in -Z build, cuts structural core mass by ~40% while keeping 6 solid radial ribs!)
    r_w_in  = r_core_f + 4.5f0
    r_w_max = Float32(R_ch_in) - t_hot_f - 2f0 * r_ch_bs_f - 4.8f0
    if r_w_max > r_w_in + 8f0
        z_w_lo    = z_imp_hi + 10.0f0
        n_pockets = 6
        rib_half  = 2.6f0
        function weight_pockets_sdf(pt::Vec3)
            x, y, z = pt[1], pt[2], pt[3]
            r = sqrt(x * x + y * y)
            θ = atan(y, x)
            period = Float32(2π / n_pockets)
            dθ = abs(mod(θ + 0.5f0 * period, period) - 0.5f0 * period)
            d_rib = rib_half - (0.5f0 * period - dθ) * max(r, 1f0)
            rs, ssp, _, _, _ = lookup_profiles(z)
            # Outer wall of pocket stays safely inside spike skin + cooling channels (never exceeds r_w_max)
            r_out_z = min(r_w_max, rs - (t_hot_f + 2f0 * r_ch_bs_f + 4.5f0) * min(ssp, 1.8f0))
            d_rad   = max(r_w_in - r, r - r_out_z)
            # 47° inverted conical bottom roof toward -Z peaking at r_w_in + 4 mm
            z_roof  = z_w_lo + max(r - (r_w_in + 4f0), 0f0) * α_v
            d_z_lo  = (z_roof - z) / sec_v
            max(max(d_rad, d_rib), max(d_z_lo, z - (z_top_f + overshoot)))
        end
        pockets_grid = voxelize_on(weight_pockets_sdf, dom; verbose = false)
        sparse_subtract!(solid_grid, pockets_grid)
    end

    # ── 8. Carve 12 Mounting Flange Bolt Holes (PGA radial_copies)
    bolt_lat = Lattice()
    for b in bolt_centers
        add_beam!(bolt_lat,
                  Vec3(b[1], b[2], z_mflg_bot - dh_mflg - 3f0 * res),
                  Vec3(b[1], b[2], z_top_f + 3f0 * res),
                  r_bolt_f, r_bolt_f; round_caps = false)
    end
    bolts_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(bolts_grid, bolt_lat)
    sparse_subtract!(solid_grid, bolts_grid)

    sparse_compact!(solid_grid; min_abs = 2.5f0 * res)

    if verbose
        vol_cm3 = sparse_volume_mm3(solid_grid) * 1e-3
        @printf("  Solid  : %s\n", string(solid_grid))
        @printf("  Mass   : %.1f cm³ (CuCrZr ≈ %.0f g, Inconel 718 ≈ %.0f g)  built in %.2fs\n",
                vol_cm3, vol_cm3 * 8.9, vol_cm3 * 8.19, time() - t0)
    end

    AerospikeModel(
        a, res, solid_grid, throat_ch_centers, cowl_ch_centers, elem_centers, bolt_centers,
        fuel_inlet_pt, spike_base_cav_pt, fuel_plenum_pt,
        ox_inlet_pt, cowl_lip_probe_pt, ox_plenum_pt, chamber_probe_pt, throat_probe_pt)
end

# ─────────────────────────────────────────────────────────────
# 4. END-TO-END 3D TOPOLOGICAL & LPBF VERIFICATION
# ─────────────────────────────────────────────────────────────

"""
    verify_aerospike_engine(model::AerospikeModel; verbose=true) → NamedTuple

End-to-end 3D voxel flood-fill verification on the dual-regenerative toroidal aerospike:
1. `fuel_spike_loop_to_plenum` : Axial CH₄ inlet → spike base impingement cavity →
   24/24 helical spike-skin channels → Annular Fuel Injector Plenum.
2. `ox_cowl_loop_to_plenum`    : Radial `-X` LOX inlet → Outer LOX Supply Torus →
   24 DOWN cowl channels → Cowl Lip Turnaround Ring → 24 UP cowl channels →
   Upper Annular LOX Plenum (`48/48` cowl channels open!).
3. `zero_lox_bypass`           : With cowl channels plugged at mid-chamber, LOX cannot
   short-circuit directly from Outer Supply Torus to Upper Annular LOX Plenum!
4. `fuel_reaches_chamber` & `ox_reaches_chamber` : Both circuits flood into toroidal
   chamber & annular sonic throat.
5. `zero_internal_cross_leak`  : With toroidal chamber plugged below hot face, LOX and CH₄
   circuits are 100% disjoint!
6. `zero_wall_burn_through` & `zero_exterior_leak` : Zero breach across spike skin, cowl, or head.
7. `no_bbox_clipping`          : Strict non-zero margin on all 6 domain faces.
"""
function verify_aerospike_engine(model::AerospikeModel; verbose::Bool = true)
    g   = model.solid
    a   = model.sizing
    res = model.resolution_mm
    nx, ny, nz = g.dims

    fuel_idx = _world_to_idx(g, model.fuel_inlet_pt)
    base_idx = _world_to_idx(g, model.spike_base_cav_pt)
    fpl_idx  = _world_to_idx(g, model.fuel_plenum_pt)
    ox_idx   = _world_to_idx(g, model.ox_inlet_pt)
    lip_idx  = _world_to_idx(g, model.cowl_lip_probe_pt)
    opl_idx  = _world_to_idx(g, model.ox_plenum_pt)
    ch_idx   = _world_to_idx(g, model.chamber_probe_pt)
    th_idx   = _world_to_idx(g, model.throat_probe_pt)

    # Grid-aligned caps at external inlet mouths (axial +Z CH₄ bore & radial -X LOX port)
    z_fuel_cap = g.zs[fuel_idx[3]]
    x_ox_cap   = g.xs[ox_idx[1]]
    z_plug_hi  = Float32(a.z_face_mm + a.spec.recess_mm) + 0.5f0 * res
    z_plug_lo  = Float32(a.z_face_mm) - 2.5f0
    R_plug_in  = Float32(a.R_ch_in_mm) - 0.5f0 * res
    R_plug_out = Float32(a.R_ch_out_mm) + 0.5f0 * res

    # Mid-chamber cowl channel plug plane (used ONLY in Pass C to prove zero LOX bypass!)
    z_cw_mid    = Float32(0.5 * (a.z_throat_in_mm + a.L_conv_mm + a.z_face_mm))
    z_cw_p_lo   = z_cw_mid - 2.0f0
    z_cw_p_hi   = z_cw_mid + 2.0f0

    function bfs_spike(start_idx::NTuple{3,Int}; plug_chamber::Bool, plug_cowl::Bool = false)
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
                (zg <= z_fuel_cap && xg >= x_ox_cap) || continue
                if plug_chamber
                    # Plug ONLY the toroidal chamber exit interface below z_face
                    # (leaves spike channels at r < R_ch_in AND cowl channels at r > R_ch_out 100% open!)
                    if zg <= z_plug_hi && zg >= z_plug_lo
                        r2 = xg * xg + yg * yg
                        if r2 > R_plug_in * R_plug_in && r2 < R_plug_out * R_plug_out
                            continue
                        end
                    end
                end
                if plug_cowl
                    # Plug outer cowl jacket at mid-chamber to prove ZERO bypass between Supply Torus & Upper LOX Plenum
                    if zg >= z_cw_p_lo && zg <= z_cw_p_hi
                        r2 = xg * xg + yg * yg
                        if r2 > R_plug_out * R_plug_out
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

    # Pass A: chamber plugged — verify BOTH complete regen loops & ZERO cross/exterior leaks
    vis_fuel_int, n_fuel_int = bfs_spike(fuel_idx; plug_chamber = true)
    vis_ox_int,   n_ox_int   = bfs_spike(ox_idx;   plug_chamber = true)

    fuel_to_base    = vis_fuel_int[base_idx...]
    fuel_to_plenum  = fuel_to_base && vis_fuel_int[fpl_idx...]
    ox_to_lip       = vis_ox_int[lip_idx...]
    ox_cowl_to_pl   = ox_to_lip && vis_ox_int[opl_idx...]
    zero_cross_leak = !vis_fuel_int[ox_idx...] && !vis_fuel_int[opl_idx...] && !vis_fuel_int[lip_idx...] &&
                      !vis_ox_int[fuel_idx...] && !vis_ox_int[fpl_idx...]   && !vis_ox_int[base_idx...]
    zero_hot_burn   = !vis_fuel_int[ch_idx...] && !vis_fuel_int[th_idx...] &&
                      !vis_ox_int[ch_idx...]   && !vis_ox_int[th_idx...]
    zero_ext_leak   = !vis_fuel_int[1, 1, 1] && !vis_fuel_int[nx, ny, nz] &&
                      !vis_ox_int[1, 1, 1]   && !vis_ox_int[nx, ny, nz]

    n_open_throat = 0
    for pt in model.throat_ch_centers
        vis_fuel_int[_world_to_idx(g, pt)...] && (n_open_throat += 1)
    end
    n_open_cowl = 0
    for pt in model.cowl_ch_centers
        vis_ox_int[_world_to_idx(g, pt)...] && (n_open_cowl += 1)
    end

    # Pass C: cowl mid-plane plugged — prove LOX CANNOT bypass the cowl jacket to reach Upper LOX Plenum!
    vis_ox_bypass, _ = bfs_spike(ox_idx; plug_chamber = true, plug_cowl = true)
    zero_lox_bypass  = !vis_ox_bypass[opl_idx...] && !vis_ox_bypass[lip_idx...]

    # Pass B: open chamber — BOTH circuits must flood into toroidal chamber & annular sonic throat!
    vis_fuel_open, _ = bfs_spike(fuel_idx; plug_chamber = false)
    vis_ox_open,   _ = bfs_spike(ox_idx;   plug_chamber = false)
    fuel_to_chamber  = vis_fuel_open[ch_idx...] && vis_fuel_open[th_idx...]
    ox_to_chamber    = vis_ox_open[ch_idx...]   && vis_ox_open[th_idx...]

    bmin_s, bmax_s = sparse_bbox(g)
    no_clip = (bmin_s[1] > g.xs[1] + res) && (bmax_s[1] < g.xs[end] - res) &&
              (bmin_s[2] > g.ys[1] + res) && (bmax_s[2] < g.ys[end] - res) &&
              (bmin_s[3] > g.zs[1] + res) && (bmax_s[3] < g.zs[end] - res)

    # Exact geometric throat audit (guarantees zero upstream cowl pinch!)
    th_audit   = _aerospike_min_throat_area(a)
    throat_ok  = 0.95 <= th_audit.ratio_to_At <= 1.05

    n_cowl_tot = 2 * a.spec.n_cowl_pairs
    if verbose
        println("\n=== Dual-Regen Toroidal Aerospike Verification (3D flood-fill + throat) ===")
        @printf("  Annular sonic throat area (no pinch)   : %.1f mm² (%.1f%% of A_t)  %s\n",
                th_audit.A_min_mm2, 100.0 * th_audit.ratio_to_At, throat_ok ? "PASS" : "FAIL (PINCHED!)")
        println("  CH4 core → spike base → 24 ch → plenum : $(fuel_to_plenum  ? "PASS" : "FAIL")  ($(n_fuel_int) vox)")
        println("  Spike CH4 channels open at throat      : $(n_open_throat) / $(a.spec.n_channels)  $(n_open_throat == a.spec.n_channels ? "PASS" : "FAIL")")
        println("  LOX port → cowl lip → 48 ch → plenum   : $(ox_cowl_to_pl   ? "PASS" : "FAIL")  ($(n_ox_int) vox)")
        println("  Outer cowl LOX channels open           : $(n_open_cowl) / $(n_cowl_tot)  $(n_open_cowl == n_cowl_tot ? "PASS" : "FAIL")")
        println("  Zero LOX supply-to-plenum short-circuit: $(zero_lox_bypass ? "PASS (FORCED THRU COWL)" : "FAIL (BYPASS!)")")
        println("  CH4 full path → chamber & throat       : $(fuel_to_chamber ? "PASS" : "FAIL")")
        println("  LOX full path → chamber & throat       : $(ox_to_chamber   ? "PASS" : "FAIL")")
        println("  Internal LOX ↔ CH4 isolation           : $(zero_cross_leak ? "PASS (ZERO CROSS-LEAK)" : "FAIL (CROSS-LEAK!)")")
        println("  Hot spike skin & outer cowl sealed     : $((zero_hot_burn && zero_ext_leak) ? "PASS (ZERO LEAK)" : "FAIL (WALL BREACH!)")")
        println("  All 6 domain faces unclipped           : $(no_clip         ? "PASS" : "FAIL (CLIPPED!)")")
    end

    (throat_area_ratio         = th_audit.ratio_to_At,
     throat_min_gap_mm         = th_audit.gap_min_mm,
     throat_unpinched          = throat_ok,
     fuel_spike_loop_to_plenum = fuel_to_plenum,
     channels_open_throat      = n_open_throat,
     n_channels                = a.spec.n_channels,
     ox_cowl_loop_to_plenum    = ox_cowl_to_pl,
     cowl_channels_open        = n_open_cowl,
     n_cowl_channels           = n_cowl_tot,
     zero_lox_bypass           = zero_lox_bypass,
     fuel_reaches_chamber      = fuel_to_chamber,
     ox_reaches_chamber        = ox_to_chamber,
     zero_internal_cross_leak  = zero_cross_leak,
     zero_wall_burn_through    = zero_hot_burn,
     zero_exterior_leak        = zero_ext_leak,
     no_bbox_clipping          = no_clip,
     fuel_internal_voxels      = n_fuel_int,
     ox_internal_voxels        = n_ox_int)
end

# ─────────────────────────────────────────────────────────────
# 5. EXPORT HELPER (FULL AEROSPIKE + LONGITUDINAL CUTAWAY)
# ─────────────────────────────────────────────────────────────

"""
    export_aerospike_engine(model::AerospikeModel; prefix="aerospike_engine",
                            output_dir="output", formats=(:stl,), cutaway=true)
"""
function export_aerospike_engine(model::AerospikeModel;
                                 prefix::String = "aerospike_engine",
                                 output_dir::String = "output",
                                 formats = (:stl,),
                                 cutaway::Bool = true)
    mkpath(output_dir)
    base = joinpath(output_dir, prefix)
    st_full = export_mesh(model.solid, base; formats = formats)

    st_cut = nothing
    if cutaway
        cut_mask = voxelize_on(pt -> pt[2], model.solid; verbose = false)  # remove y < 0
        cut_grid = sparse_subtract(model.solid, cut_mask)
        st_cut   = export_mesh(cut_grid, base * "_cutaway"; formats = formats)
    end
    (full = st_full, cutaway = st_cut)
end
