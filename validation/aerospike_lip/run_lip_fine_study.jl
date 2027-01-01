using GaSdf, Printf, LinearAlgebra

# ============================================================
#  Fine 3D lip-heating study on master 484ff2e (feat/lip-fine-map)
#  - Default sharp-lip engine, rough channels, plume = 0.25 (fixed, unmeasured)
#  - 7 cases: rim_plume = 0.00 (control), and 0.05 / 0.11 / 0.25 without and with
#    C/C tile (t = 3 mm, k = 5 W/(m·K), R_contact = 2e-4 m²·K/W)
#  - (a) Coupled full 0.40 mm maps for exact LOX state & trim_flow_ratio
#        (rim=0.00 and rim=0.25 bare already measured; 5 remaining run here)
#  - (b) Enlarged ±30° exact lip sector (z <= 24 mm, flood-fill, 1:1 geometry/laws),
#        evaluated strictly on the common 45° period |θ| <= 22.5° (no cut artifact!),
#        at dx = 0.40 mm and dx = 0.25 mm for BOTH z-grid phases:
#        on-corner (z_near0 = 0.000) and off-corner (z_near0 = +dx/4).
#  - (c) Margin check at ±34° (rim=0.25 bare, 0.25 mm) -> must move < 2 K.
#  - (d) 15° jet-symmetry check across [-22.5,-7.5], [-7.5,+7.5], [+7.5,+22.5].
#  - (e) Direct 0.18 mm control on rim=0.25 and rim=0.11 bare (both z phases).
#  - (f) Separate cut-peak check on spike_upper & cowl on the full 0.40 mm map.
# ============================================================

const TILE_SPEC = (; t_mm = 3.0, k_W_mK = 5.0, R_contact = 2e-4)

function exact_lox_state(a, Q, smooth::Bool=false)
    p = a.spec
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    h_in = cryo_props(:o2, p.p_ox_cool_in_Pa, p.T_ox_in_K).h
    T_after(q_W) = cryo_temperature(:o2, p.p_ox_cool_in_Pa, h_in + q_W / a.m_dot_ox_kg_s)
    T_col = T_after(0.5 * Q.collector)
    T_jet = T_after(Q.collector + 0.5 * Q.jets)
    T_tor = T_after(Q.collector + Q.jets)
    sized = smooth ? a.cooling_smooth : a.cooling
    T_jac = sized.T_ox_jacket_K
    scale = 1.0
    local lox_loop
    for _ in 1:25
        lox_loop = GaSdf._aerospike_lox_loop(a, p, c_star; T_torus_K=T_tor, T_jacket_K=T_jac,
                                             heat_scale=scale, allow_gas=true, rough_htc=!smooth)
        h_jac = h_in + (Q.collector + Q.jets + Q.torus) / a.m_dot_ox_kg_s
        T_jac_new = cryo_temperature(:o2, lox_loop.p_jacket_in_Pa, h_jac)
        scale_new = scale * Q.jacket / (lox_loop.ox.Q_channel_W * p.n_cowl_channels)
        done = abs(T_jac_new - T_jac) < 0.05 && abs(scale_new - scale) < 1e-4
        T_jac = 0.5 * (T_jac + T_jac_new)
        scale = 0.5 * (scale + scale_new)
        done && break
    end
    (; T_col, T_jet, T_tor, T_jac, scale, lox_loop)
end

"""
Build the exact lip geometry on an enlarged `±half_deg` sector (`z ∈ [z_bot - pad, z_hi + pad]`)
with a specified vertical grid phase `z_target_near0` (so a grid plane lands at `z = z_target_near0`).
Geometry is built ONCE per `(dx, half_deg, z_target_near0)` and reused across all 7 thermal cases!
"""
function build_lip_sector_grid(a; dx::Float64, half_deg::Float64=30.0,
                               z_hi::Float64=24.0, z_target_near0::Float64=0.0)
    t0 = time()
    res = Float32(dx)
    p = a.spec
    lg = GaSdf._aerospike_lip_geom(a, p)
    cg = GaSdf._aerospike_lip_collector_geom(a, p)

    R_e      = a.R_e_mm
    R_ch_out = a.R_ch_out_mm
    R_cowl_o = a.R_cowl_out_mm
    z_face   = a.z_face_mm
    t_hot_f  = Float32(p.t_hot_mm)
    α_v      = Float32(tan(deg2rad(47.0)))

    z_lip_bot_f  = Float32(lg.z_bot)
    z_lip_ring   = Float32(lg.z_lip)
    r_lip_ring   = Float32(lg.r_tor)
    r_lip_center = Float32(lg.r_lip_c)
    r_jet_f      = Float32(lg.r_jet)
    z_jet_f      = Float32(cg.z_jet)
    z_col_f      = Float32(cg.z_col)
    R_col_f      = Float32(cg.R_col)
    r_col_f      = Float32(cg.r_col)
    R_col_out_f  = Float32(cg.R_col_out)
    R_cowl_o_f   = Float32(R_cowl_o)
    z_col_top    = z_col_f + r_col_f + 0.5f0
    dh_col_ch    = max(R_col_out_f - R_cowl_o_f, 0.5f0) * α_v

    sin_at = sind(lg.α_tan_deg); cos_at = cosd(lg.α_tan_deg)
    jet_ax = Float32(lg.r_lip_c); jet_ay = 0f0
    jet_bx = Float32(lg.r_lip_c + cg.s_jet * sin_at); jet_by = Float32(-cg.s_jet * cos_at)
    jet_dx = jet_bx - jet_ax; jet_dy = jet_by - jet_ay; jet_L = hypot(jet_dx, jet_dy)
    jet_ux = jet_dx / jet_L; jet_uy = jet_dy / jet_L
    n_dn   = p.n_cowl_downcomers; dφ_dn = Float32(2π / n_dn); θ_dn0 = atan(jet_by, jet_bx)
    n_cw   = p.n_cowl_channels; r_dn_f = Float32(p.r_cowl_downcomer_mm)

    pad = 4.0 * dx + 2.0
    x_lo_dom  = (R_e - 4.0) * cosd(half_deg) - pad
    x_hi_dom  = Float64(R_col_out_f) + pad
    y_ext_dom = (Float64(R_col_out_f) + pad) * sind(half_deg) + pad
    # Align zs exactly so k0 lands at z_target_near0, and snap xs/ys to exact multiples of dx
    # (so ±30° and ±34° share the exact same voxel lattice inside |θ| <= 22.5°!)
    k_lo_i = floor(Int, (lg.z_bot - pad - z_target_near0) / dx)
    k_hi_i = ceil(Int,  (z_hi + pad - z_target_near0) / dx)
    zs = Float32[z_target_near0 + k * dx for k in k_lo_i:k_hi_i]
    i_lo_i = floor(Int, x_lo_dom / dx)
    i_hi_i = ceil(Int,  x_hi_dom / dx)
    xs = Float32[i * dx for i in i_lo_i:i_hi_i]
    j_ext_i = ceil(Int, y_ext_dom / dx)
    ys = Float32[j * dx for j in (-j_ext_i):j_ext_i]
    dom = SparseGrid((length(xs), length(ys), length(zs)), xs, ys, zs; bg_value=10f0 * res)
    z_near0 = Float64(zs[argmin(abs.(zs))])

    # Exact 2D segment-distance SDF for cowl inner wall (identical to build_aerospike_engine)
    dR_cw_b      = R_ch_out - R_e
    z_p_cw_b     = dR_cw_b / tan(deg2rad(a.ν_exit_deg))
    z_cw_conv    = max(2.55 * a.throat_gap_mm, 2.2 * z_p_cw_b, 10.0)
    dz_cw_p      = 0.05
    z_cw_p0      = floor((lg.z_bot - 2.0) / dz_cw_p) * dz_cw_p
    z_cw_p1      = ceil((max(z_cw_conv + 3.0, z_hi + pad + 2.0)) / dz_cw_p) * dz_cw_p
    n_cw_poly    = round(Int, (z_cw_p1 - z_cw_p0) / dz_cw_p) + 1
    z_cw_poly    = Vector{Float32}(undef, n_cw_poly)
    r_cw_poly    = Vector{Float32}(undef, n_cw_poly)
    @inbounds for k in 1:n_cw_poly
        zk = z_cw_p0 + (k - 1) * dz_cw_p
        z_cw_poly[k] = Float32(zk)
        r_cw_poly[k] = Float32(GaSdf._aerospike_cowl_in_r(a, zk))
    end
    z_cw_p0_f    = Float32(z_cw_p0)
    inv_dz_cw_f  = Float32(1.0 / dz_cw_p)
    z_cw_band_hi = Float32(z_cw_conv + 2.0)
    r_cw_band_lo = Float32(R_e - 6.0)
    r_cw_band_hi = Float32(R_ch_out + 6.0)

    @inline function cowl_in_sdf_lip(r::Float32, z::Float32)::Float32
        idx  = floor(Int, clamp((z - z_cw_p0_f) * inv_dz_cw_f + 1f0, 1f0, Float32(n_cw_poly - 1)))
        k_lo = max(1, idx - 80)
        k_hi = min(n_cw_poly - 1, idx + 80)
        d2_min = Inf32
        @inbounds for k in k_lo:k_hi
            z0 = z_cw_poly[k]; r0 = r_cw_poly[k]
            dz = z_cw_poly[k + 1] - z0; dr = r_cw_poly[k + 1] - r0
            t  = clamp(((z - z0) * dz + (r - r0) * dr) / (dz * dz + dr * dr), 0f0, 1f0)
            ez = z - (z0 + t * dz); er = r - (r0 + t * dr)
            d2 = ez * ez + er * er
            d2 < d2_min && (d2_min = d2)
        end
        @inbounds begin
            u    = clamp((z - z_cw_poly[idx]) * inv_dz_cw_f, 0f0, 1f0)
            rc_z = r_cw_poly[idx] + u * (r_cw_poly[idx + 1] - r_cw_poly[idx])
        end
        dist = sqrt(d2_min)
        return r < rc_z ? dist : -dist
    end

    function outer_and_cav_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        d_cowl_in = (z <= z_cw_band_hi && r >= r_cw_band_lo && r <= r_cw_band_hi) ?
                    cowl_in_sdf_lip(r, z) : (Float32(R_ch_out) - r)
        d_cowl_out = r - R_cowl_o_f
        d_cowl     = max(max(d_cowl_in, d_cowl_out), z_lip_bot_f - z)
        d_col_cyl  = max(r - R_col_out_f, max(z_lip_bot_f - z, z - z_col_top))
        d_col_ch   = GaSdf._sdf_capped_cone(pt, Vec3(0f0, 0f0, z_col_top),
                                            Vec3(0f0, 0f0, z_col_top + dh_col_ch), R_col_out_f, R_cowl_o_f)
        d_col_ext  = max(min(d_col_cyl, d_col_ch), d_cowl_in)
        d_outer    = min(d_cowl, d_col_ext)

        d_sup = GaSdf._sdf_teardrop_2d_negz(r - R_col_f, z - z_col_f, r_col_f)
        d_lip = GaSdf._sdf_teardrop_2d_negz(r - r_lip_center, z - z_lip_ring, r_lip_ring)
        d_jets = 100f0
        if abs(z - z_jet_f) < 4.5f0 && r > r_lip_center - 3.5f0 && r < R_col_f + 3.5f0
            θ_pt = atan(y, x)
            k0 = floor(Int, θ_pt / dφ_dn)
            for dk in -1:2
                φk = Float32(k0 + dk) * dφ_dn
                ck = cos(φk); sk = sin(φk)
                xr = x * ck + y * sk; yr = -x * sk + y * ck
                rx = xr - jet_ax; ry = yr - jet_ay
                u_al = clamp(rx * jet_ux + ry * jet_uy, 0f0, jet_L)
                d_xy = hypot(rx - u_al * jet_ux, ry - u_al * jet_uy)
                dj   = GaSdf._sdf_teardrop_2d_negz(d_xy, z - z_jet_f, r_jet_f)
                dj < d_jets && (d_jets = dj)
            end
        end
        d_cav = min(d_sup, min(d_lip, d_jets))
        max(d_outer, -d_cav)
    end

    solid = voxelize_on(outer_and_cav_sdf, dom; verbose=false)

    # Exact tapered vertical feeders (dn_ref) + helical UP channels (up_ref)
    c_dn0, s_dn0 = cos(θ_dn0), sin(θ_dn0)
    z_dn_taper = Float64(z_jet_f) + 3.0
    dn_ref = Vec3[
        Vec3(jet_bx, jet_by, z_jet_f),
        Vec3(R_col_f * c_dn0, R_col_f * s_dn0, Float32(z_dn_taper)),
        Vec3(R_col_f * c_dn0, R_col_f * s_dn0, z_col_f),
    ]
    dn_rads = Float32[r_jet_f, r_dn_f, r_dn_f]

    n_cw_pts   = 80
    z_cw_samps = collect(range(1.5, z_face; length = n_cw_pts))
    r_cw_wall  = Vector{Float64}(undef, n_cw_pts)
    z_cw_wall  = Vector{Float64}(undef, n_cw_pts)
    r_cw_rads  = Vector{Float32}(undef, n_cw_pts)
    for (idx, z) in enumerate(z_cw_samps)
        rc_in = GaSdf._aerospike_cowl_in_r(a, z)
        eps = 0.05
        sl_c = (GaSdf._aerospike_cowl_in_r(a, min(z + eps, z_face)) - GaSdf._aerospike_cowl_in_r(a, max(z - eps, 0.0))) /
               max(min(z + eps, z_face) - max(z - eps, 0.0), 1e-4)
        inv_s = 1.0 / sqrt(1.0 + sl_c * sl_c)
        r_ch  = GaSdf._aerospike_cowl_ch_r(p, z)
        off   = Float64(t_hot_f) + r_ch
        r_cw_wall[idx] = rc_in + off * inv_s
        z_cw_wall[idx] = z     - off * sl_c * inv_s
        r_cw_rads[idx] = Float32(r_ch)
    end
    θ_cw = zeros(Float64, n_cw_pts)
    for idx in 2:n_cw_pts
        z_mid = 0.5 * (z_cw_wall[idx - 1] + z_cw_wall[idx])
        ds    = hypot(z_cw_wall[idx] - z_cw_wall[idx - 1], r_cw_wall[idx] - r_cw_wall[idx - 1])
        β     = GaSdf._aerospike_cowl_helix_deg(p, max(z_mid, 0.0))
        r_mid = 0.5 * (r_cw_wall[idx - 1] + r_cw_wall[idx])
        θ_cw[idx] = θ_cw[idx - 1] + (tand(β) / r_mid) * ds
    end
    up_ref  = Vec3[Vec3(r_lip_center, 0f0, z_lip_ring)]
    up_rads = Float32[r_cw_rads[1]]
    for idx in 1:n_cw_pts
        z_cw_wall[idx] > z_hi + pad + 6.0 && break
        θ = θ_cw[idx]; r_i = Float32(r_cw_wall[idx])
        push!(up_ref,  Vec3(r_i * Float32(cos(θ)), r_i * Float32(sin(θ)), Float32(z_cw_wall[idx])))
        push!(up_rads, r_cw_rads[idx])
    end

    cowl_lat = Lattice()
    ang_pad = deg2rad(half_deg + 10.0)
    for c in 0:(n_dn - 1)
        φ = c * 2π / n_dn
        if abs(rem2pi(θ_dn0 + φ, RoundNearest)) < ang_pad
            cf, sf = Float32(cos(φ)), Float32(sin(φ))
            pts = [Vec3(v[1]*cf - v[2]*sf, v[1]*sf + v[2]*cf, v[3]) for v in dn_ref]
            for seg in 1:(length(pts) - 1)
                add_beam!(cowl_lat, pts[seg], pts[seg + 1], dn_rads[seg], dn_rads[seg + 1]; round_caps=true)
            end
        end
    end
    for c in 0:(n_cw - 1)
        φ = c * 2π / n_cw
        cf, sf = Float32(cos(φ)), Float32(sin(φ))
        pts = [Vec3(v[1]*cf - v[2]*sf, v[1]*sf + v[2]*cf, v[3]) for v in up_ref]
        if any(pt -> abs(atan(pt[2], pt[1])) < ang_pad, pts)
            for seg in 1:(length(pts) - 1)
                add_beam!(cowl_lat, pts[seg], pts[seg + 1], up_rads[seg], up_rads[seg + 1]; round_caps=true)
            end
        end
    end
    cowl_ch_grid = empty_like(dom; bg_value=10f0 * res)
    rasterize_lattice!(cowl_ch_grid, cowl_lat)
    sparse_subtract!(solid, cowl_ch_grid)

    # Flood-fill gas vs coolant once per grid
    half_tan = tand(half_deg)
    in_sector(q) = q[1] >= 0 && abs(q[2]) <= q[1] * half_tan + 0.01
    region(q) = in_sector(q) && q[3] <= z_hi
    labels = GaSdf.SparseField{UInt8}(solid)
    gas_open(I) = begin
        q = GaSdf._voxel_point(solid, I)
        q[3] <= z_hi + 2dx && in_sector(q)
    end
    at(x, z) = (argmin(abs.(solid.xs .- x)), argmin(abs.(solid.ys)), argmin(abs.(solid.zs .- z)))
    seeds = [at(R_e - 2.0, 2.0), at(Float64(R_col_f), lg.z_bot - 2.0),
             (solid.dims[1] - 1, at(0, 0)[2], at(0, z_hi - 1.0)[3])]
    n_gas = GaSdf._flood_label!(labels, solid, seeds, GaSdf._AERO_GAS, gas_open)
    n_gas > 0 || error("gas flood-fill failed")
    (; solid, labels, region, dx, half_deg, z_hi, z_near0, t_build=time() - t0)
end

function solve_on_lip_grid(a, grid, lox_state; plume::Float64=0.25, rim_plume::Float64=0.0,
                           rim_tile=nothing, smooth::Bool=false, k_W_mK::Float64=320.0)
    t0 = time()
    tile_R = rim_tile === nothing ? 0.0 : 1e-3 * rim_tile.t_mm / rim_tile.k_W_mK + rim_tile.R_contact
    w = GaSdf._aerospike_wall_laws(a, grid.labels, voxel_size(grid.solid),
                                   lox_state.T_col, lox_state.T_jet, lox_state.lox_loop;
                                   smooth, plume, rim_plume, rim_tile_R=tile_R)
    result = solve_solid_conduction(grid.solid, w.laws, w.law_at; k_W_mK, region=grid.region, verbose=false)
    t_solve = time() - t0

    # Evaluate STRICTLY on the common 45° period |θ| <= 22.5° (away from the ±half_deg adiabatic cuts!)
    T_lip = -Inf; lip_pt = Vec3(0f0, 0f0, 0f0); lip_θ = 0.0
    T_slices = [-Inf, -Inf, -Inf]   # [-22.5,-7.5], [-7.5,+7.5], [+7.5,+22.5]
    θ_slices = [0.0, 0.0, 0.0]
    T_rim = -Inf
    T_tile_hot = -Inf
    Q_col = 0.0; Q_jets = 0.0; Q_tor = 0.0
    jet_set = Set(w.jet_ids)
    lg = GaSdf._aerospike_lip_geom(a, a.spec)

    for f in result.walls
        q = GaSdf._voxel_point(grid.solid, f.solid)
        θ = rad2deg(atan(Float64(q[2]), Float64(q[1])))
        abs(θ) <= 22.5 || continue
        # Heat into LOX on the 45° common period, scaled ×8 to full engine
        if f.law == w.collector
            Q_col -= 8.0 * f.heat_W
        elseif f.law in jet_set
            Q_jets -= 8.0 * f.heat_W
        elseif f.law == w.torus
            Q_tor -= 8.0 * f.heat_W
        end
        if w.part[f.law] === :lip
            if f.T_K > T_lip
                T_lip = f.T_K; lip_pt = q; lip_θ = θ
            end
            idx_s = θ < -7.5 ? 1 : (θ <= 7.5 ? 2 : 3)
            if f.T_K > T_slices[idx_s]
                T_slices[idx_s] = f.T_K; θ_slices[idx_s] = θ
            end
        end
        # Rim surface (z <= z_bot + 0.35, r > R_e + 4) when heated (rim_plume > 0)
        if w.rim_gas > 0 && f.law == w.rim_gas
            f.T_K > T_rim && (T_rim = f.T_K)
            if rim_tile !== nothing && f.area_mm2 > 0
                th = f.T_K + 1e6 * f.heat_W / f.area_mm2 * tile_R
                th > T_tile_hot && (T_tile_hot = th)
            end
        end
    end

    # For adiabatic rim (rim_plume == 0), read max solid T on the bottom rim face directly from result.T
    if rim_plume == 0.0
        cg = GaSdf._aerospike_lip_collector_geom(a, a.spec)
        k_rim_lo = max(1, searchsortedfirst(grid.solid.zs, Float32(lg.z_bot - 0.1)))
        k_rim_hi = min(grid.solid.dims[3], searchsortedlast(grid.solid.zs, Float32(lg.z_bot + 1.2 * grid.dx)))
        for k in k_rim_lo:k_rim_hi, j in 1:grid.solid.dims[2], i in 1:grid.solid.dims[1]
            grid.solid[i, j, k] < 0f0 || continue
            q = GaSdf._voxel_point(grid.solid, (i, j, k))
            r = hypot(Float64(q[1]), Float64(q[2]))
            (a.R_e_mm + 4.0 < r < cg.R_col_out - 0.6) || continue
            abs(rad2deg(atan(Float64(q[2]), Float64(q[1])))) <= 22.5 || continue
            Tv = Float64(result.T[i, j, k])
            Tv > T_rim && (T_rim = Tv)
        end
    end

    # Also check peak over the entire ±half_deg sector (just to show the cut artifact)
    T_all = maximum(f.T_K for f in result.walls if w.part[f.law] === :lip)

    (; T_lip, r=hypot(Float64(lip_pt[1]), Float64(lip_pt[2])), z=Float64(lip_pt[3]), θ=lip_θ,
       T_all, T_slices, θ_slices, slice_span=maximum(T_slices) - minimum(T_slices),
       T_rim, T_tile_hot=(rim_tile === nothing ? NaN : T_tile_hot),
       Q_45=(; collector=Q_col, jets=Q_jets, torus=Q_tor),
       converged=result.converged, n_solid=result.n_solid, t_solve)
end

function inspect_full_map_cuts(model, m, label)
    println("\n--- [Control #6] Cut-peak check on full 0.40 mm map ($label) ---")
    a = model.sizing; g = model.solid
    # Rebuild labels & part map? No, use spatial filters matching aerospike_thermal_3d.jl parts!
    for name in (:spike_upper, :spike_lower, :cowl, :lip, :injector_face, :base)
        q = m.parts[name].point
        θ = rad2deg(atan(Float64(q[2]), Float64(q[1])))
        on_cut = abs(abs(θ) - 22.5) < 1.0
        @printf("  %-14s T_all=%6.1f K @ (r=%5.1f, z=%+6.1f, θ=%+5.1f°)  on_cut=%s\n",
                name, m.parts[name].T_K, hypot(Float64(q[1]), Float64(q[2])), Float64(q[3]), θ, on_cut)
    end
    # Also compute interior (|θ| <= 18.5°) peak specifically for spike_upper (r < 95, z > -10) and cowl (r > 95, z > 1.5)
    sp_int = maximum(f.T_K for f in m.walls if begin
        q = GaSdf._voxel_point(g, f.solid); r = hypot(Float64(q[1]), Float64(q[2]))
        abs(rad2deg(atan(Float64(q[2]), Float64(q[1])))) <= 18.5 && r < 95.0 && -5.0 < q[3] < 20.0
    end)
    cw_int = maximum(f.T_K for f in m.walls if begin
        q = GaSdf._voxel_point(g, f.solid); r = hypot(Float64(q[1]), Float64(q[2]))
        abs(rad2deg(atan(Float64(q[2]), Float64(q[1])))) <= 18.5 && r > 95.0 && 1.5 < q[3] < a.z_face_mm - 2.0
    end)
    @printf("  Interior |θ|<=18.5°: spike_upper=%.1f K (Δ=%+.1f K vs all), cowl=%.1f K (Δ=%+.1f K vs all)\n",
            sp_int, sp_int - m.parts[:spike_upper].T_K, cw_int, cw_int - m.parts[:cowl].T_K)
    flush(stdout)
end

function main()
    t_global = time()
    spec = AerospikeSpec()
    a = size_aerospike_engine(spec; verbose=false)

    # 7 cases: (name, rim_plume, has_tile)
    cases = [
        ("rim00_bare", 0.00, false),
        ("rim05_bare", 0.05, false),
        ("rim11_bare", 0.11, false),
        ("rim25_bare", 0.25, false),
        ("rim05_tile", 0.05, true),
        ("rim11_tile", 0.11, true),
        ("rim25_tile", 0.25, true),
    ]

    println("===========================================================================")
    println("  PHASE A: Coupled full 0.40 mm maps (exact LOX state + trim_flow_ratio)")
    println("===========================================================================")
    model = build_aerospike_engine(a; resolution=0.40f0, verbose=false)

    # Cached exact results for rim00_bare and rim25_bare from previous 484ff2e runs
    full_data = Dict{String,Any}()
    full_data["rim00_bare"] = (
        T_lip_map=823.30, trim=1.184, T_torus=111.31, T_out=240.77, p_out_MPa=6.34,
        Q=(; collector=32.2e3, jets=51.7e3, torus=53.4e3, jacket=614.3e3),
        T_tile_map=NaN, T_back_map=NaN, t_map=499.3
    )
    full_data["rim25_bare"] = (
        T_lip_map=895.14, trim=1.011, T_torus=122.24, T_out=269.80, p_out_MPa=5.89,
        Q=(; collector=43.2e3, jets=86.3e3, torus=61.7e3, jacket=641.5e3),
        T_tile_map=NaN, T_back_map=NaN, t_map=521.4
    )

    checked_cuts = false
    for (name, rp, tiled) in cases
        haskey(full_data, name) && continue
        t0 = time()
        m = aerospike_temperature_map(model; rim_plume=rp,
                                      rim_tile=(tiled ? TILE_SPEC : nothing),
                                      couple_lox=true, verbose=false)
        dt = time() - t0
        full_data[name] = (
            T_lip_map=m.parts[:lip].T_K, trim=m.lox.trim_flow_ratio,
            T_torus=m.lox.T_torus_K, T_out=m.lox.T_out_K, p_out_MPa=1e-6*m.lox.p_out_Pa,
            Q=m.lox.Q_W,
            T_tile_map=(tiled ? m.tile.T_hot_max_K : NaN),
            T_back_map=(tiled ? m.tile.T_back_max_K : NaN),
            t_map=dt
        )
        @printf("  %-11s (rim=%.2f, tile=%-5s): %.1fs | map T_lip=%6.1f K | trim=%.3f | T_tor=%.1f K | Q=(%.1f, %.1f, %.1f, %.1f) kW | T_tile=%.0f K\n",
                name, rp, tiled, dt, m.parts[:lip].T_K, m.lox.trim_flow_ratio, m.lox.T_torus_K,
                1e-3*m.lox.Q_W.collector, 1e-3*m.lox.Q_W.jets, 1e-3*m.lox.Q_W.torus, 1e-3*m.lox.Q_W.jacket,
                tiled ? m.tile.T_hot_max_K : NaN)
        if !checked_cuts
            inspect_full_map_cuts(model, m, name)
            checked_cuts = true
        end
        flush(stdout)
    end
    model = nothing; GC.gc()

    # Exact LOX states for all 7 cases
    lox_states = Dict(name => exact_lox_state(a, full_data[name].Q) for (name, _, _) in cases)

    println("\n===========================================================================")
    println("  PHASE B: Enlarged ±30° lip sector (read on |θ| <= 22.5°) at 0.40 & 0.25 mm")
    println("===========================================================================")
    # Build 4 reusable grids: (0.40 on/off), (0.25 on/off)
    g40_on  = build_lip_sector_grid(a; dx=0.40, half_deg=30.0, z_hi=24.0, z_target_near0=0.0)
    g40_off = build_lip_sector_grid(a; dx=0.40, half_deg=30.0, z_hi=24.0, z_target_near0=0.10)
    g25_on  = build_lip_sector_grid(a; dx=0.25, half_deg=30.0, z_hi=24.0, z_target_near0=0.0)
    g25_off = build_lip_sector_grid(a; dx=0.25, half_deg=30.0, z_hi=24.0, z_target_near0=0.0625)
    @printf("  Grids built: 0.40(on=%.3f, off=%.3f) in %.1fs | 0.25(on=%.3f, off=%.3f) in %.1fs\n",
            g40_on.z_near0, g40_off.z_near0, g40_on.t_build + g40_off.t_build,
            g25_on.z_near0, g25_off.z_near0, g25_on.t_build + g25_off.t_build)
    flush(stdout)

    csv_path = joinpath(@__DIR__, "lip_fine_results.csv")
    open(csv_path, "w") do io
        println(io, "case,rim_plume,tile,trim_ratio,T_torus_K,T_lip_map04_K," *
                    "T40_on_K,T40_off_K,T25_on_K,r25_on,z25_on,th25_on,span25_on_K," *
                    "T25_off_K,r25_off,z25_off,th25_off,span25_off_K," *
                    "T_rim25_on_K,T_tile25_on_K,dT_40to25_on_K,dT_40to25_off_K," *
                    "Qmap_col_kW,Qmap_jets_kW,Qmap_tor_kW,Qsec45_col_kW,Qsec45_jets_kW,Qsec45_tor_kW")
    end

    res25_on  = Dict{String,Any}()
    res25_off = Dict{String,Any}()
    for (name, rp, tiled) in cases
        ls = lox_states[name]
        rt = tiled ? TILE_SPEC : nothing
        r40_on  = solve_on_lip_grid(a, g40_on,  ls; rim_plume=rp, rim_tile=rt)
        r40_off = solve_on_lip_grid(a, g40_off, ls; rim_plume=rp, rim_tile=rt)
        r25_on  = solve_on_lip_grid(a, g25_on,  ls; rim_plume=rp, rim_tile=rt)
        r25_off = solve_on_lip_grid(a, g25_off, ls; rim_plume=rp, rim_tile=rt)
        res25_on[name] = r25_on; res25_off[name] = r25_off
        fd = full_data[name]
        @printf("\n  [%s] rim=%.2f tile=%s | trim=%.3f | T_tor=%.1f K\n", name, rp, tiled, fd.trim, fd.T_torus)
        @printf("    0.40 mm (±30°, |θ|<=22.5°): on=%6.2f K (r=%.2f,z=%+.2f,θ=%+5.1f°) | off=%6.2f K (r=%.2f,z=%+.2f,θ=%+5.1f°)\n",
                r40_on.T_lip, r40_on.r, r40_on.z, r40_on.θ, r40_off.T_lip, r40_off.r, r40_off.z, r40_off.θ)
        @printf("    0.25 mm (±30°, |θ|<=22.5°): on=%6.2f K (r=%.2f,z=%+.2f,θ=%+5.1f°, 15°-slices=[%.1f,%.1f,%.1f] span=%.1f K)\n",
                r25_on.T_lip, r25_on.r, r25_on.z, r25_on.θ, r25_on.T_slices..., r25_on.slice_span)
        @printf("                               off=%6.2f K (r=%.2f,z=%+.2f,θ=%+5.1f°, 15°-slices=[%.1f,%.1f,%.1f] span=%.1f K)\n",
                r25_off.T_lip, r25_off.r, r25_off.z, r25_off.θ, r25_off.T_slices..., r25_off.slice_span)
        @printf("    Δ(0.40->0.25): on=%+.1f K, off=%+.1f K | T_rim(0.25 on)=%.1f K | T_tile_hot=%.0f K\n",
                r25_on.T_lip - r40_on.T_lip, r25_off.T_lip - r40_off.T_lip, r25_on.T_rim, r25_on.T_tile_hot)
        @printf("    LOX heat check (45° period vs full map 0.40): map=(%.1f, %.1f, %.1f) vs sec0.40_off=(%.1f, %.1f, %.1f) vs sec0.25_on=(%.1f, %.1f, %.1f) kW\n",
                1e-3*fd.Q.collector, 1e-3*fd.Q.jets, 1e-3*fd.Q.torus,
                1e-3*r40_off.Q_45.collector, 1e-3*r40_off.Q_45.jets, 1e-3*r40_off.Q_45.torus,
                1e-3*r25_on.Q_45.collector, 1e-3*r25_on.Q_45.jets, 1e-3*r25_on.Q_45.torus)
        open(csv_path, "a") do io
            @printf(io, "%s,%.2f,%s,%.4f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.3f,%.2f,%.2f,%.2f,%.2f,%.3f,%.2f,%.2f,%.2f,%.1f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f\n",
                    name, rp, tiled, fd.trim, fd.T_torus, fd.T_lip_map,
                    r40_on.T_lip, r40_off.T_lip,
                    r25_on.T_lip, r25_on.r, r25_on.z, r25_on.θ, r25_on.slice_span,
                    r25_off.T_lip, r25_off.r, r25_off.z, r25_off.θ, r25_off.slice_span,
                    r25_on.T_rim, r25_on.T_tile_hot,
                    r25_on.T_lip - r40_on.T_lip, r25_off.T_lip - r40_off.T_lip,
                    1e-3*fd.Q.collector, 1e-3*fd.Q.jets, 1e-3*fd.Q.torus,
                    1e-3*r40_off.Q_45.collector, 1e-3*r40_off.Q_45.jets, 1e-3*r40_off.Q_45.torus)
        end
        flush(stdout)
    end
    g40_on = g40_off = g25_on = g25_off = nothing; GC.gc()

    println("\n===========================================================================")
    println("  PHASE C: Sector margin verification at ±34° (rim=0.25 bare, 0.25 mm)")
    println("===========================================================================")
    g34_on  = build_lip_sector_grid(a; dx=0.25, half_deg=34.0, z_hi=24.0, z_target_near0=0.0)
    g34_off = build_lip_sector_grid(a; dx=0.25, half_deg=34.0, z_hi=24.0, z_target_near0=0.0625)
    r34_on  = solve_on_lip_grid(a, g34_on,  lox_states["rim25_bare"]; rim_plume=0.25)
    r34_off = solve_on_lip_grid(a, g34_off, lox_states["rim25_bare"]; rim_plume=0.25)
    @printf("  ±34° vs ±30° (|θ|<=22.5°, 0.25 mm, rim25_bare):\n")
    @printf("    on-corner : %.2f K vs %.2f K (Δ=%+.2f K) @ θ=%+.1f°\n",
            r34_on.T_lip, res25_on["rim25_bare"].T_lip, r34_on.T_lip - res25_on["rim25_bare"].T_lip, r34_on.θ)
    @printf("    off-corner: %.2f K vs %.2f K (Δ=%+.2f K) @ θ=%+.1f°\n",
            r34_off.T_lip, res25_off["rim25_bare"].T_lip, r34_off.T_lip - res25_off["rim25_bare"].T_lip, r34_off.θ)
    g34_on = g34_off = nothing; GC.gc()
    flush(stdout)

    println("\n===========================================================================")
    println("  PHASE D: Direct 0.18 mm control (±30°, |θ|<=22.5°) on rim25_bare & rim11_bare")
    println("===========================================================================")
    # At dx=0.18: z_target_near0=0.0 puts a plane on z=0.000 (on-corner), z_target_near0=0.06 puts it off-corner
    g18_on  = build_lip_sector_grid(a; dx=0.18, half_deg=30.0, z_hi=24.0, z_target_near0=0.0)
    g18_off = build_lip_sector_grid(a; dx=0.18, half_deg=30.0, z_hi=24.0, z_target_near0=0.06)
    @printf("  0.18 mm grids built (on=%.3f, off=%.3f) in %.1fs\n",
            g18_on.z_near0, g18_off.z_near0, g18_on.t_build + g18_off.t_build)
    flush(stdout)
    for (name, rp) in (("rim25_bare", 0.25), ("rim11_bare", 0.11))
        ls = lox_states[name]
        r18_on  = solve_on_lip_grid(a, g18_on,  ls; rim_plume=rp)
        r18_off = solve_on_lip_grid(a, g18_off, ls; rim_plume=rp)
        @printf("  [%s] 0.18 mm (±30°, |θ|<=22.5°):\n", name)
        @printf("    on-corner : %6.2f K (Δ vs 0.25=%+.2f K) @ (r=%.2f,z=%+.3f,θ=%+5.1f°) | 15°-slices=[%.1f,%.1f,%.1f] span=%.1f K | %.1fs\n",
                r18_on.T_lip, r18_on.T_lip - res25_on[name].T_lip, r18_on.r, r18_on.z, r18_on.θ,
                r18_on.T_slices..., r18_on.slice_span, r18_on.t_solve)
        @printf("    off-corner: %6.2f K (Δ vs 0.25=%+.2f K) @ (r=%.2f,z=%+.3f,θ=%+5.1f°) | 15°-slices=[%.1f,%.1f,%.1f] span=%.1f K | %.1fs\n",
                r18_off.T_lip, r18_off.T_lip - res25_off[name].T_lip, r18_off.r, r18_off.z, r18_off.θ,
                r18_off.T_slices..., r18_off.slice_span, r18_off.t_solve)
        flush(stdout)
    end

    @printf("\nTotal elapsed time: %.1f min\n", (time() - t_global) / 60.0)
end

abspath(PROGRAM_FILE) == @__FILE__() && main()
